// A second solver. It reads no data from the first program.
// Uses row masks, signed cubical axes and a half turn of the lower board.
// Do not compile with -DNDEBUG.
#ifdef NDEBUG
#error Assertions must be enabled
#endif
#include <algorithm>
#include <array>
#include <cassert>
#include <cstdint>
#include <cstdlib>
#include <iostream>
#include <fstream>
#include <map>
#include <numeric>
#include <random>
#include <vector>
#include <utility>
#include <string>
#include <chrono>
#ifdef _OPENMP
#include <omp.h>
#else
int omp_get_max_threads(){return 1;}
int omp_get_thread_num(){return 0;}
#endif
using namespace std;
using U=uint64_t;using I=uint32_t;using Byte=uint8_t;
using Triple=array<int,3>; // East, South, Up as signed axes
int n,h,area; // h=n/2, area=n*h
auto start=chrono::steady_clock::now();
double clocksec(){return chrono::duration<double>(chrono::steady_clock::now()-start).count();}
vector<Triple> group;
int M[24][24],G[24][4],rev[24],turned[24],neg[24],north,south;
int code(Triple f){
    int id=find(group.begin(),group.end(),f)-group.begin();
    assert(id<24);return id;
}
int applyaxis(const Triple&a,int b){return b>0?a[b-1]:-a[-b-1];}
int cellweight[72];
U factor[24][3];
void axes(){
    // Direction order north, east, south, west.
    group.push_back({1,2,3});
    for(int i=0;i<int(group.size());i++){
        auto [x,y,z]=group[i];
        Triple next[4]={{x,-z,y},{z,y,-x},{x,z,-y},{-z,y,x}};
        for(int b=0;b<4;b++){
            int v=code(next[b]);
            if(v==int(group.size()))group.push_back(next[b]);
            G[i][b]=v;
        }
    }
    assert(group.size()==24);north=G[0][0];south=G[0][2];
    mt19937_64 rand(272777);
    // Draw precisely one coefficient per cell of the half being tested.
    // Spare array capacity for the 12-by-12 controls must not affect
    // the weights or workload distribution on the ten-square search.
    for(int i=0;i<area;i++)cellweight[i]=int(rand()%20000000)+1;
    U a[]={rand(),rand(),rand()};
    for(int i=0;i<24;i++) {
        auto&u=group[i];
        turned[i]=code({-applyaxis({-1,-2,3},u[0]),-applyaxis({-1,-2,3},u[1]),applyaxis({-1,-2,3},u[2])});
        for(int j=0;j<3;j++)factor[i][j]=a[abs(u[j])-1]*(u[j]>0?1ULL:~0ULL);
        for(int j=0;j<24;j++){
            auto [e,s,t]=group[j];
            int result=M[i][j]=code({applyaxis(u,e),applyaxis(u,s),applyaxis(u,t)});
            if(!result)rev[i]=j;
        }
    }
    for(int i=0;i<24;i++)neg[i]=G[M[south][turned[i]]][0];
}
struct Drawing{
    U horizontal;
    Triple coeff[5]; // for each path, signed sum of cell weights per axis
    Byte corner_path,corner_pose;
};
struct Walks{
    int endpoints=0;
    int k;
    int forward[12]={},left[5]={};
    vector<int> which;
};
struct Family {
    int shape;
    int pose[12]={};
    int first=0,stop=0;
    // For each edge to a lower family store the upper input vector
    // (normalized at the first cut) and the index of the lower family.
    vector<U> partners;
};
struct Partial {
    U id,row;
    bool operator<(const Partial&b)const{return id==b.id?row<b.row:id<b.id;}
};
struct Board {
    int row[6],up[6],down[6];
    void load(U bits){
        for(int y=0;y<h;y++)row[y]=(bits>>(n*y))&((1<<n)-1);
        fill_vertical();
    }
    void fill_vertical(){
        int incoming=0;
        for(int y=0;y<h;y++){
            up[y]=incoming;
            incoming=0;
            for(int x=0;x<n;x++){
                int need=2-((row[y]>>x)&1)-(((row[y]<<1)>>x)&1)-((up[y]>>x)&1);
                assert(need==0||need==1);incoming|=need<<x;
            }
            down[y]=incoming;
        }
    }
    // Paths start at a south port and stop at the second south port.
    U identify(Drawing* data, Walks* sh=nullptr, Family* f=nullptr)const{
        int rem=down[h-1],left=area,k=0;
        U key=rem;
        if(sh)sh->endpoints=rem;
        while(rem){
            assert(k<5);
            int a=__builtin_ctz(rem),y=h-1,x=a,in=2,p=0;
            for(;;){
                int pos=n*y+x;
                left--;
                if(data){
                    if(!pos){data->corner_path=k;data->corner_pose=p;}
                    int axis=group[p][2];
                    data->coeff[k][abs(axis)-1]+=axis>0?cellweight[pos]:-cellweight[pos];
                }
                int bit=1<<x;
                int d=(in!=0 && (up[y]&bit))?0:(in!=1 && (row[y]&bit))?1:
                       (in!=2 && (down[y]&bit))?2:3;
                if(d==2&&y+1==h)break;
                p=G[p][d];in=d^2;
                if(d==0)y--;else if(d==1)x++;else if(d==2)y++;else x--;
            }
            assert(x>a && (rem&(1<<x)));
            key|=U((x<<5)+p)<<(12+9*k);
            if(sh){sh->forward[a]=x;sh->forward[x]=a;sh->left[k]=a;}
            if(f){f->pose[a]=p;f->pose[x]=rev[p];}
            rem^=(1<<a)|(1<<x);k++;
        }
        if(sh)sh->k=k;
        return !left?key:0;
    }
};
vector<pair<int,int>> lines[1024];
void dfs(Board& b,int y,int in,U edges,vector<Partial>& res){
    if(y==h){
        U id=b.identify(nullptr);
        if(id) res.push_back({id,edges});
        return;
    }
    assert(y<5);for(auto [z,out]:lines[in]){
        b.row[y]=z;b.up[y]=in;b.down[y]=out;
        dfs(b,y+1,out,edges|(U(z)<<(y*n)),res);
    }
}
vector<Drawing> raw;
vector<Family> fam;
vector<Walks> shapes;
void prepare(){
    assert(n<=10);
    for(int up=0;up<(1<<n);up++)for(int z=0;z<(1<<(n-1));z++){
        int x=0,out=0;
        for(;x<n;x++){
            int need=2-((up>>x)&1)-((z>>x)&1)-(((z<<1)>>x)&1);
            if(need<0||need>1)break;
            out|=need<<x;
        }
        if(x==n)lines[up].push_back({z,out});
    }
    vector<vector<Partial>> local(lines[0].size());
    #pragma omp parallel for schedule(dynamic,1)
    for(int i=0;i<int(local.size());i++){
        Board b;auto [z,out]=lines[0][i];
        b.row[0]=z;b.up[0]=0;b.down[0]=out;
        dfs(b,1,out,z,local[i]);
    }
    vector<Partial> all;for(auto&v:local)all.insert(all.end(),v.begin(),v.end());
    local.clear();
    sort(all.begin(),all.end());
    raw.resize(all.size());
    map<U,int> ids;
    if(n==10)fam.reserve(1024500);
    for(int j=0;j<int(all.size());j++){
        if(!j||all[j-1].id!=all[j].id){
            Walks w{};Board b;
            b.load(all[j].row);
            Family f;
            U id=b.identify(nullptr,&w,&f);
            assert(id==all[j].id);
            U type=w.endpoints;
            for(int k=0;k<w.k;k++)type|=U(w.forward[w.left[k]])<<(12+k*4);
            auto t=ids.emplace(type,shapes.size());
            if(t.second)shapes.push_back(w);
            f.first=j;f.shape=t.first->second;
            shapes[f.shape].which.push_back(fam.size());
            fam.push_back(move(f));
        }
        fam.back().stop=j+1;
    }
    #pragma omp parallel for schedule(static)
    for(int i=0;i<int(all.size());i++){
        Board b;raw[i].horizontal=all[i].row;
        b.load(all[i].row);
        U key=b.identify(&raw[i]);assert(key==all[i].id);
    }
    cerr<<clocksec()<<" covers "<<raw.size()<<" families "<<fam.size()<<endl;
}
struct Join{
    int k=0,src[5]={},dst[5]={},below;
    Join(int i,int j):below(j){
        auto&a=shapes[i];auto&b=shapes[j];
        int s=a.left[0],x=s;
        do{
            src[k]=x;
            dst[k]=n-1-a.forward[x];
            x=n-1-b.forward[dst[k]];
            k++;
        }while(x!=s);
    }
};
vector<vector<Join>> joins;
vector<I> base;
U total;
void combine(){
    joins.resize(shapes.size());
    for(int i=0;i<int(shapes.size());i++){
        int mask=0;for(int x=0;x<n;x++)if((shapes[i].endpoints>>x)&1)mask|=1<<(n-1-x);
        for(int j=0;j<int(shapes.size());j++)if(mask==shapes[j].endpoints){
            Join l(i,j);
            if(l.k==shapes[i].k)joins[i].push_back(l);
        }
    }
    U cycles=0,returns=0,part=0,units=0;
    #pragma omp parallel for schedule(dynamic,32) reduction(+:cycles,returns,part,units)
    for(int i=0;i<int(fam.size());i++){
        auto&t=fam[i];auto&w=shapes[t.shape];
        int r[12]={};
        vector<U> tmp;
        for(auto&l:joins[t.shape]){
            for(int j:shapes[l.below].which){
                auto&b=fam[j];int p=0;
                for(int k=0;k<l.k;k++){
                    int x=l.src[k],z=l.dst[k];
                    r[x]=p; r[n-1-z]=M[p][t.pose[x]];
                    p=M[r[n-1-z]][neg[b.pose[z]]];
                }
                U paths=U(t.stop-t.first)*(b.stop-b.first);
                cycles+=paths;
                if(p)continue;
                returns+=paths;
                int code=0;
                for(int k=w.k-1;k>=1;k--)code=(code<<5)|r[w.left[k]];
                tmp.push_back((U(code)<<32)|I(j));
            }
        }
        sort(tmp.begin(),tmp.end());
        t.partners.assign(tmp.begin(),tmp.end());
        part+=tmp.size();
        for(size_t j=0;j<tmp.size();j++)if(!j||((tmp[j]^tmp[j-1])>>32))units++;
    }
    total=0;base.resize(fam.size()+1);
    for(int i=0;i<int(fam.size());i++){
        auto&t=fam[i];base[i]=total;
        for(size_t j=0;j<t.partners.size();j++)
            if(!j||((t.partners[j]^t.partners[j-1])>>32))total+=t.stop-t.first;
    }
    assert(total<(1ULL<<32));base.back()=total;
    cerr<<clocksec()<<" cycles "<<cycles<<" returns "<<returns<<" directed joins "<<part<<" input vectors "<<units<<" records "<<total<<endl;
    if(n==10)assert(cycles==467260456608ULL&&returns==39351741716ULL);
}
// A linear coordinate of the array: each cell has a fixed scalar weight,
// and the label is a signed coordinate axis. Calculations modulo 2^64.
// Equality of arrays IMPLIES equality of projections, for any weights.
using Inputs=array<int,5>;
Inputs decode(I c){
    Inputs p{};for(int j=1;j<=4;j++){p[j]=c&31;c>>=5;}return p;
}
U projection(const Drawing&d,const Inputs&p,int k,int normal){
    U sum=0;
    for(int j=0;j<k;j++){
        auto f=factor[M[normal][p[j]]];
        auto&c=d.coeff[j];
        sum+=f[0]*c[0]+f[1]*c[1]+f[2]*c[2];
    }
    return sum;
}
int normalize(const Drawing&d,const Inputs&p){
    return rev[M[p[d.corner_path]][d.corner_pose]];
}
vector<I> jump;
struct Entry{
    int family,row;I offset;
    explicit Entry(I id){
        family=jump[id>>6];
        while(base[family+1]<=id)family++;
        auto&t=fam[family];
        int size=t.stop-t.first;
        row=t.first+(id-base[family])%size;
        offset=(id-base[family])/size;
    }
};
struct Completion {
    U key;int bottom;
    bool operator<(const Completion&b)const{return key<b.key;}
};
void generate(const Entry&e,vector<Completion>&v){
    auto&t=fam[e.family];auto&s=shapes[t.shape];
    auto& edges=t.partners;
    I rank=0;size_t j=0;
    while(rank<e.offset){
        I c=edges[j]>>32;
        do{j++;}while(j<edges.size()&&(edges[j]>>32)==c);
        rank++;
    }
    assert(j<edges.size());
    I code0=edges[j]>>32;auto p=decode(code0);
    int rel[12]={};
    int normal=normalize(raw[e.row],p);
    int rot=code({-1,-2,3});
    // Index by ports in bottom-local order, using their actual poses
    // after the downward seam steps. Rotation by 180 degrees permutes
    // the horizontal axes but leaves the upward coordinate invariant.
    for(int i=0;i<s.k;i++){
        int x=s.left[i],y=s.forward[x];
        rel[n-1-x]=M[M[p[i]][south]][rot];
        rel[n-1-y]=M[M[M[p[i]][t.pose[x]]][south]][rot];
    }
    v.clear();
    for(;j<edges.size()&&(edges[j]>>32)==code0;j++){
        auto&b=fam[I(edges[j])];auto&w=shapes[b.shape];
        Inputs q{};
        for(int i=0;i<w.k;i++){
            int a=w.left[i];
            q[i]=rel[a];
            assert(M[q[i]][b.pose[a]]==rel[w.forward[a]]);
        }
        for(int l=b.first;l<b.stop;l++)v.push_back({projection(raw[l],q,w.k,normal),l});
    }
    assert(!v.empty());
    sort(v.begin(),v.end());
}
struct Totals{
    U processed=0,classes=0,pairs=0,expanded=0,comparisons=0,ties=0;
    Totals& operator+=(const Totals&b){
        processed+=b.processed;classes+=b.classes;pairs+=b.pairs;
        expanded+=b.expanded;comparisons+=b.comparisons;ties+=b.ties;
        return *this;
    }
};
// Compare bottom projections for every projected upper equality with
// a change strictly before the last row. No common-port pose test and
// no restriction to the centered square are used in this solver.
struct Worker {
    vector<Entry> candidates;
    vector<vector<Completion>> lists;
    Totals count;
    void test(const U* data,int nrec){
        candidates.clear();
        U prior=(U(1)<<(area-n))-1;
        bool diff=false;
        for(int i=0;i<nrec;i++){
            candidates.emplace_back(I(data[i]));
            if((raw[candidates.back().row].horizontal^raw[candidates[0].row].horizontal)&prior)diff=true;
        }
        if(!diff)return;
        count.classes++;
        if(int(lists.size())<nrec)lists.resize(nrec);
        for(int i=0;i<nrec;i++){
            generate(candidates[i],lists[i]);
            count.expanded+=lists[i].size();
            for(int j=0;j<i;j++){
                if(!((raw[candidates[i].row].horizontal^raw[candidates[j].row].horizontal)&prior))continue;
                count.pairs++;count.comparisons+=lists[i].size()*lists[j].size();
                auto&a=lists[i];auto&b=lists[j];
                size_t x=0,y=0;
                while(x<a.size()&&y<b.size()){
                    if(a[x].key<b[y].key)x++;
                    else if(a[x].key>b[y].key)y++;
                    else{
                        count.ties++;
                        #pragma omp critical
                        cout<<"Inspect four horizontal masks "<<raw[candidates[i].row].horizontal<<" "<<raw[a[x].bottom].horizontal<<" "<<raw[candidates[j].row].horizontal<<" "<<raw[b[y].bottom].horizontal<<endl;
                        x++;y++;
                    }
                }
            }
        }
    }
};
constexpr int K=11,BINS=1<<K;
Totals solve(int rounds){
    assert(rounds>0&&!(rounds&(rounds-1))&&rounds<=4096);
    jump.resize((total>>6)+1);
    for(I i=0,k=0;i<jump.size();i++){
        while(k+1<base.size()&&base[k+1]<=64*i)k++;
        jump[i]=k;
    }
    int threads=omp_get_max_threads();
    vector<vector<U>> table(threads*BINS);
    for(auto&x:table)x.reserve(32+total/(table.size()*rounds)*1.12);
    vector<Worker>w(threads);
    for(int part=0;part<rounds;part++){
        for(auto&v:table)v.clear();
        #pragma omp parallel for schedule(dynamic,64)
        for(int i=0;i<int(fam.size());i++){
            int startbin=omp_get_thread_num()*BINS;
            auto&t=fam[i];auto&s=shapes[t.shape];
            I last=~I(0);
            I ordinal=base[i];
            for(auto item:t.partners){
                I mask=item>>32;
                if(mask==last)continue;
                last=mask;
                auto inputs=decode(mask);
                for(int z=t.first;z<t.stop;z++){
                    auto&d=raw[z];
                    U key=projection(d,inputs,s.k,normalize(d,inputs));
                    if(int(key&(rounds-1))==part){
                        int pos=(key>>16)&(BINS-1);
                        table[startbin+pos].push_back((key&0xffffffff00000000ULL)|ordinal);
                    }
                    ordinal++;
                }
            }
            assert(ordinal==base[i+1]);
        }
        #pragma omp parallel for schedule(dynamic,2)
        for(int b=0;b<BINS;b++){
            vector<U> tmp;
            auto&worker=w[omp_get_thread_num()];
            tmp.reserve(64+total/(BINS*rounds)*1.1);
            for(int k=0;k<threads;k++){
                auto&a=table[k*BINS+b];tmp.insert(tmp.end(),a.begin(),a.end());
            }
            sort(tmp.begin(),tmp.end());
            worker.count.processed+=tmp.size();
            for(size_t i=0,l;i<tmp.size();i=l){
                l=i+1;
                while(l<tmp.size()&&(tmp[l]>>32)==(tmp[i]>>32))l++;
                if(l>i+1)worker.test(&tmp[i],int(l-i));
            }
        }
        Totals t;
        for(auto&v:w)t+=v.count;
        cerr<<clocksec()<<" round "<<part<<" processed "<<t.processed<<" groups "<<t.classes<<" pairs "<<t.pairs<<" expanded "<<t.expanded<<" comparisons "<<t.comparisons<<" projected ties "<<t.ties<<endl;
    }
    Totals t;
    for(auto&v:w)t+=v.count;
    assert(t.processed==total);
    return t;
}
// Restricted tests only. In these two tests draw each of the known
// cycles directly and input its halves. The half turn of the lower
// board matches the convention in combine(). Only horizontal masks
// for the first h-1 rows are required to test an earlier difference.
void seed(int turn) {
    const string words[]={"EEESSWNWSSSSENNEEEENESEESSSWSWNNENWWWSESSSWWSESENENESENNENNNNNNWSWNWWWSWNNEEEEEEESSSSSSSSWSESSWNWSWNWSWWWNWSWWWNNESENENWWWNEEEEENWNNWSSWWWNNNNNN","EEESSENNEEEEEEESSSSSSSSWSESSWNWSWNWSWWWNWSWWWNNESENENWWWNEEEEENWNNESESSSWWSESENENESENNENNNNNNWSWNWWWSEESEESSSWSWNNENWWNWWWWNNWSSSSENESSWWWNNNNNN"};
    map<array<int,6>,int> seen;
    map<U,int> types,families;
    for(auto&word:words) {
        array<int,6> rows[2]={};
        int x=turn?n-1:0,y=0;
        for(char ch:word) {
            int d=(int(string("NESW").find(ch))+turn)%4;
            if(d==1||d==3) {
                int j=x-(d==3);
                if(y<h)rows[0][y]|=1<<j;
                else rows[1][n-1-y]|=1<<(n-2-j);
            }
            x+=(d==1)-(d==3);y+=(d==2)-(d==0);
            assert(x>=0&&x<n&&y>=0&&y<n);
        }
        for(auto&row:rows)seen[row]=0;
    }
    vector<pair<U,Drawing>> tmp;
    for(const auto& pair:seen) {
        Board board{};
        copy(pair.first.begin(),pair.first.end(),board.row);
        board.fill_vertical();
        Drawing t{};
        for(int j=0;j<h-1;j++)t.horizontal|=U(board.row[j])<<(j*n);
        Walks w{};Family f{};
        U id=board.identify(&t,&w,&f);
        assert(id);
        U type=w.endpoints;
        for(int k=0;k<w.k;k++)type|=U(w.forward[w.left[k]])<<(12+k*4);
        auto p=types.emplace(type,shapes.size());
        if(p.second)shapes.push_back(w);
        f.shape=p.first->second;
        auto q=families.emplace(id,fam.size());
        if(q.second){shapes[f.shape].which.push_back(fam.size());fam.push_back(move(f));}
        tmp.emplace_back(id,t);
    }
    for(auto [id,index]:families){
        auto&f=fam[index];f.first=raw.size();
        for(auto&item:tmp)if(item.first==id)raw.push_back(item.second);
        f.stop=raw.size();
    }
}
int main(int argc,char**argv){
    n=argc>1?atoi(argv[1]):10;
    bool control=n==0||n==1;
    int turn=n;
    if(control)n=12;else assert(n>=2&&n<=10&&n%2==0);
    h=n/2;area=h*n;
    axes();
    if(control)seed(turn);else prepare();
    combine();
    Totals stats=solve(argc>2?atoi(argv[2]):(n==10?16:1));
    if(control){
        assert(stats.ties>0);
        cout<<"Positive control "<<turn<<" detected."<<endl;
        return 0;
    }
    if(stats.ties){cout<<"Unresolved projected equalities"<<endl;return 1;}
    cout<<"Side "<<n<<": zero projected matches with an earlier row difference."<<endl;
}
