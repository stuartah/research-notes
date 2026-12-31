// Finding and counting routes for a rolling die. Exhaustive square check.
// Build: c++ -std=c++17 -O3 -fopenmp ten.cpp -o ten
// Run:   OMP_NUM_THREADS=6 ./ten 10
// Run ./ten 0 for two restricted positive controls on the 12 x 12 example.
// OpenMP is optional. The search writes no large files.
// A nonzero result for side ten would print each literal witness.
// The top, east and south entries name the faces in these positions.
// The group element for a walk is its result from (1,2,3). Multiplication
// mult[a][b] means walk a followed by walk b. Every orientation has a
// unique face relabeling from the reference orientation.
#include <random>
#ifdef NDEBUG
#error Use assertions
#endif
#include <algorithm>
#include <array>
#include <cassert>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <iostream>
#include <vector>
#include <utility>
#include <string>
#include <map>
#include <numeric>
#include <chrono>

#include <unordered_map>

#ifdef _OPENMP
#include <omp.h>
#else
static int omp_get_thread_num(){return 0;}
static int omp_get_max_threads(){return 1;}
#endif
using namespace std;
using u8=uint8_t; using u32=uint32_t; using u64=uint64_t;
using Pose=array<int,3>;
enum {E,S,W,N};
struct Die {
    Pose g[24];
    int face[24][7], go[24][4], mult[24][24], inv[24], flip[24], other[24];
    int id(Pose x) const {
        int i=int(find(g,g+24,x)-g);
        assert(i<24); return i;
    }
    Die() {
        vector<Pose> v{{1,2,3}};
        for(size_t i=0;i<v.size();i++) {
            auto [t,e,s]=v[i];
            Pose a[]={{7-e,t,s},{7-s,e,t},{e,7-t,s},{s,e,7-t}};
            for(int d=0;d<4;d++){
                int j=int(find(v.begin(),v.end(),a[d])-v.begin());
                if (j==int(v.size())) v.push_back(a[d]);
                go[i][d]=j;
            }
        }
        assert(v.size()==24); copy(v.begin(),v.end(),g);
        for(int i=0;i<24;i++){
            auto [t,e,s]=g[i];
            int f[]={0,t,e,s,7-s,7-e,7-t};
            copy(f,f+7,face[i]);
            for(int j=0;j<24;j++){
                auto [x,y,z]=g[j];
                int k=mult[i][j]=id({f[x],f[y],f[z]});
                if(!k) inv[i]=j;
            }
            // Reflect the board across the horizontal cut. Conjugate
            // the rotation by the reflection exchanging north and south.
            int a[]={0,1,2,4,3,5,6};
            flip[i]=id({a[t],a[e],a[7-s]});
        }
        for(int i=0;i<24;i++){
            for(int j=0;j<24;j++)assert(mult[flip[i]][flip[j]]==flip[mult[i][j]]);
            for(int d=0;d<4;d++)assert(flip[go[i][d]]==go[flip[i]][(d%2?d^2:d)]);
            // Both rolls crossing the cut are charged to the bottom path.
            other[i]=go[mult[go[0][S]][flip[i]]][N];
        }
    }
};
const Die D;
const auto started=chrono::steady_clock::now();
double now(){return chrono::duration<double>(chrono::steady_clock::now()-started).count();}
// Split n x n into congruent top and reflected bottom halves (even n<=10).
// A right-edge bitmap determines a cover. Down edges follow from degree two.
// The last row may have down edges ending at ports on the horizontal cut.
struct Cover {
    int n,m,delta[4];
    int inc[72]={};
    explicit Cover(int side):n(side),m(n*n/2),delta{1,n,-1,-n}{assert(n>=2&&n<=12&&!(n&1));}
    bool place(int i,int right){
        int left=i%n && (inc[i-1]&(1<<E));
        int up=i>=n && (inc[i-n]&(1<<S));
        int down=2-left-up-right;
        if(down<0||down>1)return false;
        inc[i]=(left<<W)|(up<<N)|(right<<E)|(down<<S);
        return true;
    }
    void restore(u64 bits){
        for(int i=0;i<m;i++){
            int x=i%n;
            int right;
            if(n==12){
                // For just the positive controls omit the last column
                // and the two forced upper-corner edges, leaving 64 bits.
                right=x==11?0:(i==0||i==10)?1:(bits>>((i/n)*11+x-(i<n?1:2)))&1;
            } else right=(bits>>i)&1;
            assert(!right||i%n<n-1);
            bool ok=place(i,right);
            assert(ok);
        }
    }
    template<class Visitor> inline u64 trace(Visitor& see) const {
        int used=0,count=0,k=0;
        u64 key=0;
        for(int a=0;a<n;a++) {
            int v=m-n+a;
            if((used>>a&1)||!(inc[v]&(1<<S)))continue;
            int back=S,r=0;
            for(;;) {
                see(k,v,r);
                count++;
                int d=__builtin_ctz(unsigned(inc[v]^(1<<back)));
                if(d==S&&v>=m-n)break;
                r=D.go[r][d];back=d^2;v+=delta[d];
            }
            int b=v-(m-n);
            assert(a<b && !(used>>b&1));
            used|=(1<<a)|(1<<b);
            assert(k<5); // at most five paths, four in the positive tests
            key|=u64((b<<5)|r)<<(9*k++);
        }
        // Unvisited vertices form cycles internal to this half.
        return count==m ? (key<<n)|used : 0;
    }
    template<class F> void enumerate(int i,u64 bits,F& f) {
        if(i==m) {
            auto nop=[](int,int,int){};
            u64 key=trace(nop);
            if(key)f(key,bits);
            return;
        }
        if(place(i,0))enumerate(i+1,bits,f);
        if(i%n<n-1 && place(i,1))enumerate(i+1,bits|(1ULL<<i),f);
    }
};
struct Summary {
    u64 code=0;
    u32 begin=0, count=0, base=0;
    u8 r[12]={};  // path transformation, from either end
};
struct Shape {
    int mask=0,k=0;
    int mate[12]={},left[6]={};
    vector<int> groups;
};
struct Link {
    int other, k, a[6]={},b[6]={};
    Link(int j,const Shape& p,const Shape& q):other(j),k(0){
        assert(p.mask==q.mask);
        int v=p.left[0];
        do{
            a[k]=v;b[k]=p.mate[v];
            v=q.mate[b[k]]; k++;
        }while(v!=p.left[0]);
    }
};
struct Catalogue {
    int n;
    vector<u64> bits;
    vector<Summary> groups;
    vector<Shape> shapes;
    vector<vector<Link>> links;
    vector<vector<u32>> poses; // One entry per feasible input vector modulo a common rotation
    u64 nt=0;
    explicit Catalogue(int side):n(side){}
    void generate() {
        assert(n<=10);
        using Rec=pair<u64,u64>;
        vector<vector<Rec>> parts(1<<(n-1));
        #pragma omp parallel for schedule(dynamic,1)
        for(int b=0;b<(1<<(n-1));b++){
            Cover c(n);
            bool ok=true;
            for(int j=0;j<n;j++)if(!c.place(j,(b>>j)&1)){ok=false;break;}
            if(!ok)continue;
            auto add=[&](u64 key,u64 data){parts[b].emplace_back(key,data);};
            c.enumerate(n,b,add);
            sort(parts[b].begin(),parts[b].end());
        }
        vector<Rec> all;
        for(auto&part:parts)all.insert(all.end(),part.begin(),part.end());
        parts.clear();
        sort(all.begin(),all.end());
        for(auto [key,x]:all){
            if(groups.empty()||key!=groups.back().code){
                Summary g;g.code=key;g.begin=bits.size();
                groups.push_back(g);
            }
            groups.back().count++;bits.push_back(x);
        }
        cerr<<now()<<"  covers "<<bits.size()<<"  summaries "<<groups.size()<<endl;
    }
    void structure(){
        map<u64,int> lookup;
        for(int i=0;i<int(groups.size());i++){
            Summary&g=groups[i]; int mask=g.code&((1<<n)-1);
            u64 v=g.code>>n, id=mask;
            Shape s;s.mask=mask;
            while(mask){
                int a=__builtin_ctz(mask),b=(v>>5)&15,r=v&31;
                assert(a<b && b<n && r<24 && (mask&(1<<b)));
                mask^=(1<<a)|(1<<b);
                s.mate[a]=b;s.mate[b]=a;s.left[s.k]=a;
                g.r[a]=r;g.r[b]=D.inv[r];
                id|=u64(b)<<(n+4*s.k);s.k++;v>>=9;
            }
            auto p=lookup.emplace(id,int(shapes.size()));
            if(p.second)shapes.push_back(s);
            shapes[p.first->second].groups.push_back(i);
        }
        links.resize(shapes.size());
        for(int i=0;i<int(shapes.size());i++)for(int j=0;j<int(shapes.size());j++){
            auto&p=shapes[i];auto&q=shapes[j];
            if(p.mask!=q.mask)continue;
            Link l(j,p,q);
            if(l.k==p.k)links[i].push_back(l);
        }
    }
    static u32 pack(const Shape&p,const int* r){
        u32 key=0;
        assert(r[p.left[0]]==0);
        for(int h=1;h<p.k;h++) key|=r[p.left[h]]<<(5*(h-1));
        return key;
    }
    // Start at the leftmost crossing on the upper side of the cut. Traverse alternating
    // paths of the two halves until the first crossing is reached again.
    template<class T> void visit(int i,int a,T& use) const {
        const auto& t=groups[a];
        int r[12]={};
        for(auto&l:links[i]){
            for(int b:shapes[l.other].groups){
                auto&s=groups[b];int v=0;
                for(int h=0;h<l.k;h++){
                    int x=l.a[h],y=l.b[h];r[x]=v;
                    r[y]=D.mult[v][t.r[x]];
                    v=D.mult[r[y]][D.other[s.r[y]]];
                }
                if(!v)use(b,r);
            }
        }
    }
    void assign(){
        poses.resize(groups.size());
        vector<pair<int,int>> jobs;
        for(int i=0;i<int(shapes.size());i++)for(int a:shapes[i].groups)jobs.emplace_back(i,a);
        u64 restored=0,joined=0,unrestricted=0;
        #pragma omp parallel for schedule(dynamic,32) reduction(+:restored,joined)
        for(int j=0;j<int(jobs.size());j++){
            auto [i,a]=jobs[j];auto&p=shapes[i];
            auto& xs=poses[a];
            auto use=[&](int b,const int* r){
                restored+=u64(groups[b].count)*groups[a].count; joined++;
                xs.push_back(pack(p,r));
            };
            visit(i,a,use);
            sort(xs.begin(),xs.end());
            xs.erase(unique(xs.begin(),xs.end()),xs.end());
        }
        u64 s=0;
        for(int i=0;i<int(groups.size());i++){
            groups[i].base=nt;s+=poses[i].size();
            nt+=u64(groups[i].count)*poses[i].size();
        }
        vector<u64> size(shapes.size());
        for(size_t i=0;i<shapes.size();i++)for(int a:shapes[i].groups)size[i]+=groups[a].count;
        for(size_t i=0;i<shapes.size();i++)for(auto&l:links[i])unrestricted+=size[i]*size[l.other];
        cerr<<now()<<"  unrestricted "<<unrestricted<<endl;
        assert(nt<(1ULL<<32));
        cerr<<now()<<"  successful summary pairs "<<joined<<"  oriented summaries "<<s<<"  labeled covers "<<nt<<"  returning cycles "<<restored<<endl;
        if(n==10)assert(unrestricted==467260456608ULL && nt==1919397439 && restored==39351741716ULL);
        if(n==8)assert(unrestricted==4638576 && restored==422242);
        if(n==6)assert(unrestricted==1072 && restored==134);
        if(n==4)assert(unrestricted==6 && restored==2);
        if(n==2)assert(unrestricted==1 && restored==0);
    }
};
struct Item {
    u64 bits;   // right edges of the cover
    u32 g,ordinal,mac;
    int mask;
};
struct Indexed : Catalogue {
    vector<u32> jump;
    explicit Indexed(int n):Catalogue(n){}
    void index(){
        jump.resize((nt>>6)+1);
        for(size_t i=0,j=0;i<jump.size();i++){
            while(j+1<groups.size() && groups[j+1].base<=i*64)++j;
            jump[i]=j;
        }
    }
    Item get(u32 ord)const {
        u32 g=jump[ord>>6];
        while(g+1<groups.size() && groups[g+1].base<=ord)g++;
        auto&s=groups[g];
        u32 range=poses[g].size(), offset=ord-s.base;
        assert(range && offset<range*s.count);
        return {bits[s.begin+offset/range],g,ord,poses[g][offset%range],int(s.code&((1<<n)-1))};
    }
};
// At column x of the last upper row, the unique upper-half path through
// the vertex can be traced from its left cut port. Its starting pose,
// relative to the first port, is stored in mac. Relabel everything to
// make the north-west corner have the reference pose.
struct Upper {
    int n;
    u8 label[72]={},pose[72]={};
    int norm;
    explicit Upper(int n,const Item& it,const Indexed& c):n(n) {
        Cover a(n);a.restore(it.bits);
        auto see=[&](int j,int v,int r){
            int p=j==0 ? 0 : ((it.mac>>(5*(j-1)))&31);
            pose[v]=D.mult[p][r];
        };
        u64 x=a.trace(see); assert(x==c.groups[it.g].code);
        norm=D.inv[pose[0]];
        for(int v=0;v<a.m;v++){
            pose[v]=D.mult[norm][pose[v]];
            label[v]=D.g[pose[v]][0];
        }
    }
    bool same(const Upper&b)const{return equal(label,label+n*n/2,b.label);}
    int at(int x)const{return pose[n*n/2-n+x];}
    bool agree(const Upper&b,int common)const {
        while(common){
            int x=__builtin_ctz(common);
            if(at(x)!=b.at(x))return false;
            common&=common-1;
        }
        return true;
    }
};
struct Limits {
    int n;
    u64 inside[6]={},row[6]={};
    explicit Limits(int n):n(n){
        for(int y=0;y<n/2;y++)for(int x=0;x+1<n;x++){
            if(n==12&&!y&&(x==0||x==10))continue;
            int bit=n==12?11*y+x-(y==0?1:2):n*y+x;
            row[y]|=1ULL<<bit;
            for(int r=0;r<=y&&r<=x&&x+1<n-r;r++)inside[r]|=1ULL<<bit;
        }
    }
    int depth(u64 diff)const{
        if(!diff)return 0;
        int r=0;while(r<n/2&&!(diff&row[r]))r++;assert(r<n/2);
        if((diff&~inside[r])!=0)return 0;
        return n/2-r;
    }
};
struct Search: Indexed {
    vector<int> shape;
    unordered_map<u64,int> bycode;
    explicit Search(int n):Indexed(n){}
    void init(){
        index();
        shape.resize(groups.size());
        for(int i=0;i<24;i++)assert(D.other[D.other[i]]==i);
        for(int i=0;i<int(shapes.size());i++)
            for(int a:shapes[i].groups)shape[a]=i;
        bycode.reserve(groups.size());
        for(int i=0;i<int(groups.size());i++)bycode.emplace(groups[i].code,i);
        assert(bycode.size()==groups.size());
    }
    void extend(const Item&it,const Upper&p,vector<u64>&m)const{
        m.clear();
        // For each feasible lower matching the upper port poses force
        // a unique rotation on every lower path. Reconstruct the exact
        // family key and include every cover that has this key.
        for(auto& l:links[shape[it.g]]){
            auto&q=shapes[l.other];
            u64 code=0;
            for(int j=0;j<q.k;j++){
                int x=q.left[j],y=q.mate[x];
                int rotation=D.mult[D.inv[p.at(x)]][p.at(y)];
                int local=D.other[rotation]; // inverse transformation is the same map
                code|=u64((y<<5)|local)<<(9*j);
            }
            auto w=bycode.find((code<<n)|q.mask);
            if(w==bycode.end())continue;
            auto& g=groups[w->second];
            m.insert(m.end(),bits.begin()+g.begin,bits.begin()+g.begin+g.count);
        }
        assert(!m.empty());
    }
    // Rebuild both halves literally and trace the full cycle going east.
    // This last comparison does not depend on normalization formulas
    // or the numerical index that was used to form the short list.
    string route(u64 a,u64 b,string&word)const{
        Cover hi(n),lo(n); hi.restore(a);lo.restore(b);
        int m=n*n/2, back=S,v=0,pose=0;
        string ans(n*n,'.');word.clear();
        for(int j=0;j<n*n;j++){
            assert(v>=0 && v<n*n && ans[v]=='.');
            ans[v]='0'+D.g[pose][0];
            int f=v<m?v:n*(n-1-v/n)+v%n;
            int inc=v<m?hi.inc[f]:lo.inc[f];
            if(v>=m)inc=(inc&5)|((inc&2)<<2)|((inc&8)>>2);
            assert((inc>>back)&1);
            int d=__builtin_ctz(unsigned(inc^(1<<back)));
            word+="ESWN"[d];
            v+=hi.delta[d];
            back=d^2;pose=D.go[pose][d];
        }
        assert(v==0&&back==S&&pose==0);
        return ans;
    }
};
// For each path collect the sum of weights of the cells displaying each
// reference digit. Renaming the faces only permutes these six sums.
// Mark::index is exactly the sum of weight[cell] * normalized_label[cell]
// modulo 2^64, with the normalized north-west corner at (1,2,3).
struct HalfMark {
    u64 weight[5][7];
    int path,local;
};
struct Mark {
    u64 value[5][24]; int root[24],which;
    void init(const HalfMark&m,int k){
        which=m.path;
        for(int a=0;a<24;a++){
            root[a]=D.inv[D.mult[a][m.local]];
            for(int j=0;j<k;j++){
                u64 sum=0;
                for(int d=1;d<=6;d++)sum+=m.weight[j][d]*D.face[a][d];
                value[j][a]=sum;
            }
        }
    }
    template<int k> inline u64 index(u32 x)const{
        int y=which?((x>>(5*(which-1)))&31):0;
        int a=root[y];u64 r=value[0][a];
        for(int j=1;j<k;j++){
            r+=value[j][D.mult[a][x&31]];
            x>>=5;
        }
        return r;
    }
};
static const int B=12,NB=1<<B;
// A shard stores an ordinal in the low 32 bits and the high 32 bits
// of the weighted sum above it. Bin and pass use disjoint low bits.
// Each ordinal appears exactly once. Any two identical label arrays
// necessarily share all selected bits, independently of the weights.
struct Shard {
    vector<vector<u64>> bin;
    Shard(size_t cap):bin(NB){for(auto&v:bin)v.reserve(cap);}
    template<int K> inline void add(const Mark&m,u32 base,const vector<u32>&in,int mod,int round){
        u32 ord=base;
        for(u32 x:in){
            u64 h=m.index<K>(x);
            if((int(h>>B)&(mod-1))==round)bin[h&(NB-1)].push_back((h&0xffffffff00000000ULL)|ord);
            ++ord;
        }
    }
};
struct Stats {
    u64 total=0,raw=0,screen[7]={},actual[7]={},possible[7]={},sameMask[7]={};
    vector<u64> ids;
};
vector<u64> shortlist(const Search& c,int mod) {
    const int n=c.n;
    const int start=0,end=mod;
    Limits limits(n);
    vector<Stats> stat(omp_get_max_threads());
    auto f=[&](const vector<Item>&a){
        auto&t=stat[omp_get_thread_num()];t.total+=a.size();
        for(size_t i=0;i<a.size();i++)for(size_t j=0;j<i;j++){
            auto&x=a[i];auto&y=a[j];t.raw++;
            int d=limits.depth(x.bits^y.bits);
            // Depth one confines BOTH full cycles' differences to a
            // 2x2 block, impossible as shown in the accompanying proof.
            if(d<2)continue;
            t.screen[d]++;
            Upper p(n,x,c),q(n,y,c);
            if(!p.same(q))continue;
            t.actual[d]++;
            if(!p.agree(q,x.mask&y.mask))continue;
            t.possible[d]++;
            t.sameMask[d]+=(x.mask==y.mask);
            assert(x.ordinal>y.ordinal);
            t.ids.push_back((u64(x.ordinal)<<32)|y.ordinal);
        }
    };
    u64 weight[72];mt19937_64 gen(43837219);
    for(auto&x:weight)x=gen();
    int threads=omp_get_max_threads();
    vector<Shard> sh;
    for(int i=0;i<threads;i++)sh.emplace_back(c.nt/(u64(threads)*NB*mod)*1.14+16);
    u64 total=0;
    for(int pass=start;pass<end;pass++){
        for(auto&piece:sh)for(auto&v:piece.bin)v.clear();
        #pragma omp parallel
        {
            Cover co(n);auto&slot=sh[omp_get_thread_num()];
            #pragma omp for schedule(dynamic,64)
            for(int i=0;i<int(c.groups.size());i++){
                auto&g=c.groups[i];auto&in=c.poses[i];if(in.empty())continue;
                int k=__builtin_popcount(g.code&((1<<n)-1))/2;
                for(u32 j=0;j<g.count;j++){
                    co.restore(c.bits[g.begin+j]);
                    HalfMark info{};
                    auto see=[&](int path,int v,int r){
                        info.weight[path][D.g[r][0]]+=weight[v];
                        if(v==0){info.path=path;info.local=r;}
                    };
                    auto key=co.trace(see);
                    assert(key==g.code);
                    Mark m;m.init(info,k);
                    u32 base=g.base+j*in.size();
                    switch(k){
                        case 1:slot.add<1>(m,base,in,mod,pass);break;
                        case 2:slot.add<2>(m,base,in,mod,pass);break;
                        case 3:slot.add<3>(m,base,in,mod,pass);break;
                        case 4:slot.add<4>(m,base,in,mod,pass);break;
                        case 5:slot.add<5>(m,base,in,mod,pass);break;
                        default:abort();
                    }
                }
            }
        }
        cerr<<now()<<"  distributed round "<<pass<<endl;
        u64 count=0;
        #pragma omp parallel for schedule(dynamic,4) reduction(+:count)
        for(int b=0;b<NB;b++){
            vector<u64> a;
            a.reserve(c.nt/(u64(mod)*NB)*1.1+32);
            for(auto&piece:sh){auto&v=piece.bin[b];a.insert(a.end(),v.begin(),v.end());}
            sort(a.begin(),a.end());
            count+=a.size();
            vector<Item> candidates;
            for(size_t i=0,j;i<a.size();i=j){
                j=i+1;
                while(j<a.size() && (a[j]>>32)==(a[i]>>32))++j;
                if(j==i+1)continue;
                candidates.clear();
                for(size_t k=i;k<j;k++)candidates.push_back(c.get(u32(a[k])));
                f(candidates);
            }
        }
        total+=count;
        cerr<<now()<<"  round "<<pass<<" entries "<<count<<endl;
    }
    u64 processed=total;
    assert(processed==c.nt);
    vector<u64> list;
    u64 tagged=0,raw=0;
    for(auto&t:stat){
        tagged+=t.total;raw+=t.raw;
        list.insert(list.end(),t.ids.begin(),t.ids.end());
    }
    cerr<<"processed "<<processed<<"  tagged "<<tagged<<"  bucket pairs "<<raw<<endl;
    cerr<<"depth  central  exact  shared_pose  same_mask"<<endl;
    for(int d=2;d<=n/2;d++){
        u64 a=0,b=0,h=0,l=0;
        for(auto&t:stat){a+=t.screen[d];b+=t.actual[d];h+=t.possible[d];l+=t.sameMask[d];}
        cerr<<d<<"  "<<a<<"  "<<b<<"  "<<h<<"  "<<l<<endl;
    }
    sort(list.begin(),list.end());
    assert(adjacent_find(list.begin(),list.end())==list.end());
    cerr<<now()<<"  paired candidates "<<list.size()<<endl;
    return list;
}
int finish(const Search&c,const vector<u64>&pairs){
    int n=c.n;Limits limits(n);
    u64 sides=0,raw=0,comparisons=0,hits=0;
    vector<string> witnesses;
    #pragma omp parallel reduction(+:sides,raw,comparisons,hits)
    {
        vector<u64> a,b;
        #pragma omp for schedule(dynamic,64)
        for(size_t i=0;i<pairs.size();i++){
            auto x=c.get(pairs[i]>>32),y=c.get(u32(pairs[i]));
            auto p=Upper(n,x,c),q=Upper(n,y,c);
            assert(p.same(q)&&p.agree(q,x.mask&y.mask));
            c.extend(x,p,a);c.extend(y,q,b);
            int d=limits.depth(x.bits^y.bits);
            assert(d>=2);
            u64 outside=~limits.inside[n/2-d];
            sides+=a.size()+b.size();raw+=a.size()*b.size();
            auto compare=[&](u64 u,u64 v){
                ++comparisons;
                string w1,w2;
                auto first=c.route(x.bits,u,w1);
                auto second=c.route(y.bits,v,w2);
                assert(first.substr(0,n*n/2)==second.substr(0,n*n/2));
                if(first==second){
                    assert(w1!=w2);
                    hits++;
                    #pragma omp critical
                    witnesses.push_back(first+" "+w1+" "+w2);
                }
            };
            // A full collision in the chosen orientation has no differing
            // edge outside the centered square, also in the lower half.
            if(a.size()*b.size()<=4096){
                for(u64 u:a)for(u64 v:b)if(!((u^v)&outside))compare(u,v);
            }else{
                auto less=[&](u64 i,u64 j){return (i&outside)<(j&outside);};
                sort(a.begin(),a.end(),less);sort(b.begin(),b.end(),less);
                size_t k=0;
                for(u64 u:a){
                    while(k<b.size()&&less(b[k],u))++k;
                    for(size_t l=k;l<b.size()&&!less(u,b[l]);l++)compare(u,b[l]);
                }
            }
        }
    }
    sort(witnesses.begin(),witnesses.end());
    for(auto&s:witnesses)cout<<s<<'\n';
    cout<<n<<" candidate pairs "<<pairs.size()<<" individual completions "<<sides<<" all combinations "<<raw<<" literal comparisons "<<comparisons<<" equal arrays "<<hits<<endl;
    cerr<<now()<<"  done"<<endl;
    return int(hits);
}
// Restricted positive controls. Only the upper and reflected lower
// halves of the two Figure 2 walks are admitted. We do
// not enumerate an unrestricted 12 x 12 grid. A quarter turn produces
// a second test, separating the alternatives across the cut.
void seed(Search&c,int turns){
    string word[]={"EEESSWNWSSSSENNEEEENESEESSSWSWNNENWWWSESSSWWSESENENESENNENNNNNNWSWNWWWSWNNEEEEEEESSSSSSSSWSESSWNWSWNWSWWWNWSWWWNNESENENWWWNEEEEENWNNWSSWWWNNNNNN","EEESSENNEEEEEEESSSSSSSSWSESSWNWSWNWSWWWNWSWWWNNESENENWWWNEEEEENWNNESESSSWWSESENENESENNENNNNNNWSWNWWWSEESEESSSWSWNNENWWNWWWWNNWSSSSENESSWWWNNNNNN"};
    vector<pair<u64,u64>> records;
    for(string w:word){
        u64 bit[2]={};int x=turns?11:0,y=0;
        bool right[12][12]={};
        for(char ch:w){
            int d=(string("ESWN").find(ch)+turns)%4;
            if(d==E||d==W)right[y][x-(d==W)]=true;
            x+=(d==E)-(d==W);y+=(d==S)-(d==N);
            assert(0<=x&&x<12&&0<=y&&y<12);
        }
        for(int t=0;t<2;t++){
            for(int i=0;i<6;i++)for(int j=0;j<11;j++)if(right[t?11-i:i][j]){
                if(!i&&(j==0||j==10))continue;
                bit[t]|=1ULL<<(11*i+j-(i==0?1:2));
            }
            Cover a(12);a.restore(bit[t]);
            auto noop=[](int,int,int){};
            u64 key=a.trace(noop);assert(key);
            records.emplace_back(key,bit[t]);
        }
    }
    sort(records.begin(),records.end());
    records.erase(unique(records.begin(),records.end()),records.end());
    for(auto [key,x]:records){
        if(c.groups.empty()||key!=c.groups.back().code){
            Summary g;g.code=key;g.begin=c.bits.size();c.groups.push_back(g);
        }
        c.groups.back().count++;c.bits.push_back(x);
    }
}
int solve(int n,int mod,int turns=-1) {
    Search c(n);
    if(turns<0)c.generate();else seed(c,turns);
    c.structure();c.assign();c.init();
    auto list=shortlist(c,mod);
    return finish(c,list);
}
int main(int argc,char**argv){
    int n=argc>=2?atoi(argv[1]):10;
    if(n==0){
        for(int j=0;j<2;j++){
            int count=solve(12,1,j);
            assert(count>0);
        }
        return 0;
    }
    assert(n>=2&&n<=10&&!(n&1));
    int mod=argc>=3?atoi(argv[2]):(n==10?8:1);
    assert(mod>0&&!(mod&(mod-1))&&mod<=(1<<20));
    int hits=solve(n,mod);
    return hits?1:0;
}
