/*
 * a118478_verify.cpp -- independent exact threshold verifier for A118478.
 * Ken Clements / ChatGPT, December 2026.
 *
 * Input: a two-column b-file OR a118478_mitm console output.
 * Verify a claimed K by exhaustive search for all admissible 0 <= k <= K
 * in the canonical residue interval [0,P). The search uses a conservative
 * 64-bit fixed-point filter; surviving allocations are reconstructed exactly
 * with GMP and incremental CRT (Garner-style), not floating-point arithmetic.
 *
 * For each prime p_i, let d_i be the inverse of P/p_i modulo p_i, and
 * w_i = (p_i-d_i)/p_i. A subset S corresponds to k/P = frac(sum_S w_i).
 * Set Q=2^64, a_i=floor(Q*w_i). For a subset, let a=sum_S a_i mod Q.
 * Since 0 <= sum_S(Q*w_i-a_i) < r (or <= r for the empty subset),
 * floor(Q*k/P) == a + floor(sum of rounding errors) (mod Q).
 * Thus k <= K implies a is in the circular interval [-r, floor(Q*K/P)].
 * All arithmetic in the filter is exact integer arithmetic. False positives
 * are allowed and checked with GMP; false negatives are excluded by this bound.
 *
 * Gray-code subset generation, interleaved prime groups, std::sort, circular
 * interval sweep, and incremental exact CRT are independent of the original
 * solver's full-width modular arithmetic, positive-idempotent maximization,
 * contiguous partition, qsort and descending maximum-partner search.
 *
 * Build macOS: brew install gmp (if needed), then
 *   clang++ -O3 -std=c++17 -pthread -I"$(brew --prefix gmp)/include" \
 *     -L"$(brew --prefix gmp)/lib" a118478_verify.cpp -lgmpxx -lgmp -o a118478_verify
 * Linux: g++ -O3 -std=c++17 -pthread a118478_verify.cpp -lgmpxx -lgmp -o a118478_verify
 * Run: ./a118478_verify A118478_run_66.txt 1 66 --cap 28 --threads 10
 * Each stored entry is 16 bytes; two 2^28 lists occupy 8 GiB in total.
 * No large sorting scratch arrays. Use --cap 29 for 16 GiB if RAM permits.
 */
#include <gmpxx.h>
#include <algorithm>
#include <atomic>
#include <chrono>
#include <climits>
#include <cstdint>
#include <cstdlib>
#include <exception>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <limits>
#include <map>
#include <mutex>
#include <stdexcept>
#include <string>
#include <thread>
#include <vector>
#include <sstream>

using U = std::uint64_t;
using W = unsigned __int128;
using Big = mpz_class;
static_assert(sizeof(U)==8 && ULONG_MAX==UINT64_MAX, "requires a 64-bit LP64 platform");
static constexpr W Q = W(1)<<64;

struct Entry { U key, mask; };
static_assert(sizeof(Entry)==16, "unexpected entry size");
using Clock = std::chrono::steady_clock;

static void require(bool b, const char* msg) { if (!b) throw std::runtime_error(msg); }
static bool digits(const std::string& s) {
    return !s.empty() && std::all_of(s.begin(),s.end(),[](char c){return c>='0'&&c<='9';});
}
static int number(const std::string& s, int lo, int hi) {
    require(digits(s),"invalid integer argument");
    unsigned long v=std::stoul(s);
    require(v>=static_cast<unsigned long>(lo)&&v<=static_cast<unsigned long>(hi),"integer argument out of range");
    return static_cast<int>(v);
}
static std::map<int,Big> read_claims(const std::string& path) {
    std::ifstream f(path); require(bool(f),"cannot open claims file");
    std::map<int,Big> claims;
    std::string line,a,b;
    while(std::getline(f,line)) {
        std::istringstream ss(line);
        if(!(ss>>a>>b)||!digits(a)||!digits(b)) continue;
        // Accept exactly two columns, an inline comment, or a genuine solver
        // result row. In particular, ignore curl progress-meter numeric lines.
        std::string rest;
        if(ss>>rest && rest[0]!='#') {
            std::string bits,split,seconds,status;
            if(!(ss>>bits>>split>>seconds>>status) || !digits(bits) ||
               split.empty() || split.front()!='(' || split.back()!=')') continue;
            require(status=="witness-ok","source result did not report witness-ok");
        }
        int r=number(a,1,120);
        Big k; require(k.set_str(b,10)==0,"invalid decimal claim");
        require(claims.emplace(r,k).second,"duplicate order in claims file");
    }
    require(!f.bad(),"input read failure");
    require(!claims.empty(),"no candidate values found");
    return claims;
}
static std::vector<unsigned long> first_primes(int r) {
    std::vector<unsigned long> p;
    for(unsigned long n=2; static_cast<int>(p.size())<r; ++n) {
        bool prime=true;
        for(auto d:p) { if(d>n/d) break; if(n%d==0){prime=false;break;} }
        if(prime) p.push_back(n);
    }
    return p;
}
// Extended Euclid, not a trial-inverse search. All arguments are small primes.
static unsigned long invmod(unsigned long a,unsigned long p) {
    long t=0,newt=1, b=static_cast<long>(p), c=static_cast<long>(a);
    while(c) { long q=b/c; long t1=t-q*newt; t=newt;newt=t1;
        long r1=b-q*c; b=c;c=r1; }
    require(b==1,"noninvertible CRT multiplier");
    t%=static_cast<long>(p); if(t<0)t+=static_cast<long>(p);
    require((a*static_cast<unsigned long>(t))%p==1,"inverse validation failed");
    return static_cast<unsigned long>(t);
}
struct Context {
    int r;
    std::vector<unsigned long> p, prefix_inv;
    std::vector<Big> prefix;
    std::vector<U> weight;
    Big P,K;
    std::vector<int> groups[3];
    U upper, width;
    Context(int order,const Big& claim,int cap):r(order),p(first_primes(order)),K(claim) {
        prefix.reserve(r+1); prefix.emplace_back(1);
        for(int i=0;i<r;++i){
            prefix_inv.push_back(invmod(mpz_fdiv_ui(prefix.back().get_mpz_t(),p[i]),p[i]));
            prefix.push_back(prefix.back()*p[i]);
        }
        P=prefix.back();
        require(K>0 && K<P,"claimed start must lie in [1,P-1]");
        require(admissible(K),"claimed value is not admissible");
        for(int i=0;i<r;++i){
            // Compute (P/p_i) modulo p_i without dividing a big integer.
            unsigned long m=1;
            for(int j=0;j<r;++j) if(i!=j) m=(m*p[j])%p[i];
            unsigned long d=invmod(m,p[i]);
            // floor(2^64 * (p_i-d)/p_i), exactly, with a 128-bit numerator.
            weight.push_back(static_cast<U>(Q*(p[i]-d)/p[i]));
        }
        Big scaled=(K<<64)/P;
        require(scaled>=0 && mpz_sizeinbase(scaled.get_mpz_t(),2)<=64,"scaled threshold overflow");
        upper=static_cast<U>(scaled.get_ui());
        W w=W(upper)+static_cast<unsigned>(r);
        width=w>=Q?UINT64_MAX:static_cast<U>(w);
        int a=std::min(cap,r/2), b=std::min(cap,r-a), h=r-a-b;
        require(h>=0 && h<=40,"too many chunks: raise --cap (or reduce range)");
        int sizes[3]={a,b,h};
        // Interleave groups instead of splitting into contiguous prime ranges.
        for(int i=0,g=0;i<r;++i){
            while(static_cast<int>(groups[g].size())==sizes[g]) g=(g+1)%3;
            groups[g].push_back(i); g=(g+1)%3;
        }
    }
    bool admissible(const Big& x) const {
        for(auto d:p){ auto m=mpz_fdiv_ui(x.get_mpz_t(),d); if(m!=0 && m!=d-1)return false; }
        return true;
    }
    Big reconstruct(U a,U b,U h) const {
        // Independent exact CRT: extend a solution modulo the product of the
        // preceding primes. No full-width idempotent sum is used here.
        U masks[3]={a,b,h};
        bool chosen[120]={};
        for(int g=0;g<3;++g) for(size_t j=0;j<groups[g].size();++j)
            chosen[groups[g][j]]=(masks[g]>>j)&1;
        Big k=0;
        for(int i=0;i<r;++i){
            auto d=p[i], cur=mpz_fdiv_ui(k.get_mpz_t(),d);
            auto target=chosen[i]?d-1:0;
            auto t=((target+d-cur)*prefix_inv[i])%d;
            k+=prefix[i]*t;
        }
        require(k>=0 && k<P && admissible(k),"exact CRT reconstruction invariant failed");
        // Check the original allocation, not merely divisibility.
        for(int i=0;i<r;++i)
            require(mpz_fdiv_ui(k.get_mpz_t(),p[i])==(chosen[i]?p[i]-1:0),"CRT allocation mismatch");
        return k;
    }
    U chunk_key(U mask) const {
        U sum=0;
        while(mask){unsigned j=__builtin_ctzll(mask);sum+=weight[groups[2][j]];mask&=mask-1;}
        return sum;
    }
};
static std::vector<Entry> make_list(const Context& c,int g) {
    const auto& idx=c.groups[g];
    size_t n=size_t(1)<<idx.size();
    std::vector<Entry> v(n);
    U sum=0;
    for(size_t i=1;i<n;++i){
        unsigned j=__builtin_ctzll(static_cast<U>(i));
        U gray=static_cast<U>(i)^(static_cast<U>(i)>>1);
        if((gray>>j)&1)sum+=c.weight[idx[j]];else sum-=c.weight[idx[j]];
        v[i]={sum,gray};
    }
    std::sort(v.begin(),v.end(),[](const Entry& a,const Entry& b){return a.key<b.key;});
    // Every Gray mask was generated once. Sorting retains duplicate keys.
    require(std::is_sorted(v.begin(),v.end(),[](const Entry&a,const Entry&b){return a.key<b.key;}),"sort invariant failed");
    return v;
}
static size_t upper_index(const std::vector<Entry>& v,U t) {
    return std::upper_bound(v.begin(),v.end(),t,[](U x,const Entry& e){return x<e.key;})-v.begin();
}
struct Result {
    U chunks=0, candidates=0, zeros=0, witnesses=0, smaller=0;
    Big minimum=0;
};
static void increment(U& x){require(x!=UINT64_MAX,"counter overflow");++x;}
static void add_counter(U& x,U y){require(y<=UINT64_MAX-x,"counter overflow");x+=y;}

// For a fixed chunk and A entry, qualifying B keys are precisely those in
// the circular interval [t-width,t], t=upper-base-A.key (mod Q).
// Split sorted A at upper-base: t decreases on each of the two runs.
// Maintain j = number of B keys <= t; visit the circular predecessors of t
// until the interval is exhausted. Every duplicate B key is visited separately.
// Unlike an extremum search, we enumerate ALL pairs in the conservative interval.
static void scan_chunk(const Context& c,const std::vector<Entry>& A,const std::vector<Entry>& B,
                       U h,Result& result) {
    U endpoint=c.upper-c.chunk_key(h);
    size_t split=upper_index(A,endpoint);
    for(int run=0;run<2;++run){
        size_t begin=run?split:0,end=run?A.size():split;
        if(begin==end)continue;
        size_t j=upper_index(B,endpoint-A[begin].key);
        for(size_t i=begin;i<end;++i){
            U t=endpoint-A[i].key;
            while(j && B[j-1].key>t)--j;
            size_t k=j?j-1:B.size()-1;
            // Unsigned subtraction is exactly the circular backward distance.
            // The full-list cap also handles a filter spanning the whole circle.
            for(size_t visited=0;visited<B.size();++visited){
                if(t-B[k].key>c.width)break;
                increment(result.candidates);
                Big x=c.reconstruct(A[i].mask,B[k].mask,h);
                if(x==0)increment(result.zeros);
                else if(x<=c.K){
                    if(x==c.K)increment(result.witnesses);else increment(result.smaller);
                    if(result.minimum==0||x<result.minimum)result.minimum=x;
                }
                k=k?k-1:B.size()-1;
            }
        }
    }
    increment(result.chunks);
}
static Result verify(const Context& c,int threads,bool quiet) {
    size_t a=size_t(1)<<c.groups[0].size(),b=size_t(1)<<c.groups[1].size();
    U chunks=U(1)<<c.groups[2].size();
    if(!quiet){
        std::cerr<<"r="<<c.r<<" split="<<c.groups[0].size()<<","<<c.groups[1].size()<<","<<c.groups[2].size()
            <<" lists="<<std::fixed<<std::setprecision(2)<<((double(a)+double(b))*sizeof(Entry)/(1ULL<<30))<<" GiB"
            <<" chunks="<<chunks<<" filter_width="<<c.width<<"\n";
    }
    // Parallel independent list construction. Thread creation failures and
    // worker exceptions are fatal, never silently treated as success.
    std::vector<Entry>A,B;
    std::exception_ptr ep;
    std::thread builder([&]{try{A=make_list(c,0);}catch(...){ep=std::current_exception();}});
    try{B=make_list(c,1);}catch(...){builder.join();throw;}
    builder.join(); if(ep)std::rethrow_exception(ep);
    require(A.size()==a&&B.size()==b,"list length mismatch");
    if(!quiet)std::cerr<<"r="<<c.r<<" lists sorted; starting exhaustive filtered scan\n";
    int nt=static_cast<int>(std::min<U>(threads,chunks));
    std::atomic<U> next{0},done{0};
    std::atomic<bool> stop{false};
    std::mutex lock;
    std::vector<Result> result(nt);
    std::vector<std::thread> workers;workers.reserve(nt);
    U report_step=std::max<U>(1,chunks/16);
    auto worker=[&](int i){try{
        while(!stop.load(std::memory_order_relaxed)){
            U h=next.fetch_add(1,std::memory_order_relaxed);if(h>=chunks)break;
            scan_chunk(c,A,B,h,result[i]);
            U d=done.fetch_add(1,std::memory_order_relaxed)+1;
            if(!quiet&&(d==chunks||d%report_step==0)){
                std::lock_guard<std::mutex> g(lock);std::cerr<<"r="<<c.r<<" completed "<<d<<"/"<<chunks<<" chunks\n";
            }
        }
    }catch(...){std::lock_guard<std::mutex> g(lock);if(!ep)ep=std::current_exception();stop=true;}};
    try{for(int i=0;i<nt;++i)workers.emplace_back(worker,i);}catch(...){stop=true;for(auto& t:workers)t.join();throw;}
    for(auto& t:workers)t.join();
    if(ep)std::rethrow_exception(ep);
    Result total;
    for(const auto& v:result){
        add_counter(total.chunks,v.chunks);add_counter(total.candidates,v.candidates);
        add_counter(total.zeros,v.zeros);add_counter(total.witnesses,v.witnesses);add_counter(total.smaller,v.smaller);
        if(v.minimum!=0&&(total.minimum==0||v.minimum<total.minimum))total.minimum=v.minimum;
    }
    require(done==chunks&&total.chunks==chunks,"incomplete chunk coverage");
    require(total.zeros==1,"zero allocation not encountered exactly once");
    require(total.witnesses==1,"claimed witness not encountered exactly once");
    return total;
}

// Independent, deliberately simple brute-force enumerator for small P.
static Big brute(const Context& c){
    require(c.P<=10000000,"brute force self-test primorial too large");
    for(unsigned long k=1;k<c.P.get_ui();++k)if(c.admissible(Big(k)))return Big(k);
    throw std::runtime_error("brute force failed");
}
static void selftest(){
    const unsigned long expected[]={1,2,5,14,209,714,714,62985};
    for(int r=1;r<=8;++r){
        Context c(r,Big(expected[r-1]),2);require(brute(c)==c.K,"brute force disagrees");
        for(int cap=1;cap<=4;++cap){
            Context x(r,c.K,cap);auto res=verify(x,3,true);
            require(res.smaller==0&&res.minimum==x.K,"self-test threshold mismatch");
        }
    }
    // Deliberately nonminimal but admissible threshold. Must discover smaller values.
    Context c(6,Big(30029),2);auto res=verify(c,3,true);
    require(res.minimum==714&&res.smaller>0,"negative test failed to detect nonminimal value");
    // Deliberately inadmissible threshold must be rejected before the sweep.
    bool rejected=false;try{Context bad(5,Big(210),2);}catch(const std::exception&){rejected=true;}
    require(rejected,"inadmissible threshold accepted");
    // At K=P-1 every allocation must survive, independently of rounding.
    for(int r=1;r<=12;++r){
        Big P=1;for(auto p:first_primes(r))P*=p;
        Context all(r,P-1,3);auto v=verify(all,3,true);
        require(v.candidates==(U(1)<<r)&&v.smaller==(U(1)<<r)-2,"full-residue test failed");
    }
    // Synthetic approximate keys deliberately create collisions and wraparound.
    // Compare the circular interval sweep directly against every pair, for every
    // chunk, including zero-width and full-circle intervals. Reconstruction is
    // still exact; synthetic keys are used only to test enumeration coverage.
    Context z(6,Big(714),2);
    z.weight={0,UINT64_MAX,1,U(1)<<63,UINT64_MAX,0};
    auto A=make_list(z,0), B=make_list(z,1);
    for(U upper:{U(0),U(1),U(1)<<63,UINT64_MAX}){
        for(U width:{U(0),U(1),U(3),U(1)<<63,UINT64_MAX}){
            z.upper=upper;z.width=width;
            for(U h=0;h<(U(1)<<z.groups[2].size());++h){
                Result v;scan_chunk(z,A,B,h,v);U expected=0;
                for(auto a:A)for(auto b:B)
                    if(upper-z.chunk_key(h)-a.key-b.key<=width)++expected;
                require(v.candidates==expected,"circular interval coverage mismatch");
            }
        }
    }
    std::cout<<"SELFTEST PASS: brute force, four partitions, bad claims, full CRT coverage, circular wrap and duplicate keys\n";
}
int main(int argc,char** argv){
    try{
        if(argc==2&&std::string(argv[1])=="--self-test"){selftest();return 0;}
        if(argc<4){std::cerr<<"usage: "<<argv[0]<<" CLAIMS R_FROM R_TO [--cap 28] [--threads 10]\n       "<<argv[0]<<" --self-test\n";return 2;}
        int from=number(argv[2],1,120),to=number(argv[3],from,120),cap=28,threads=10;
        for(int i=4;i<argc;++i){std::string arg=argv[i];require(i+1<argc,"missing option argument");
            if(arg=="--cap")cap=number(argv[++i],1,29);
            else if(arg=="--threads")threads=number(argv[++i],1,256);
            else throw std::runtime_error("unknown option: "+arg);
        }
        auto claims=read_claims(argv[1]);
        for(int r=from;r<=to;++r)require(claims.count(r)==1,"missing requested order in claims file");
        std::cout<<"# r claimed status minimum smaller_hits witness_hits zero_hits filtered_candidates chunks seconds\n";
        bool ok=true;
        for(int r=from;r<=to;++r){
            auto start=Clock::now();Context c(r,claims.at(r),cap);Result v=verify(c,threads,false);
            bool pass=v.smaller==0&&v.minimum==c.K;
            auto seconds=std::chrono::duration<double>(Clock::now()-start).count();
            std::cout<<r<<" "<<c.K<<" "<<(pass?"PASS":"FAIL_NONMINIMAL")<<" "<<v.minimum<<" "<<v.smaller<<" "
                <<v.witnesses<<" "<<v.zeros<<" "<<v.candidates<<" "<<v.chunks<<" "<<std::fixed<<std::setprecision(3)<<seconds<<std::endl;
            ok=ok&&pass;
        }
        std::cout<<(ok?"ALL REQUESTED ORDERS PASS":"VERIFICATION FAILED")<<std::endl;return ok?0:1;
    }catch(const std::exception& e){std::cerr<<"FATAL: "<<e.what()<<"\n";return 2;}
}