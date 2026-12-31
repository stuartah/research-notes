// Hamiltonian grid cycles, with and without restoration of the die's pose.
// Build with c++ -std=c++17 -O3 returns.cpp -o returns and run ./returns.
// Independent of the Python checks. Counts are undirected edge sets.
// The bottom half is a half turn of a second top half. Its paths include
// both rolls across the middle seam. Top paths exclude both seam rolls.
#ifdef NDEBUG
#error Run with assertions enabled.
#endif
#include <algorithm>
#include <array>
#include <cassert>
#include <cstdint>
#include <iostream>
#include <map>
#include <unordered_map>
#include <vector>

using namespace std;
using Count = uint64_t;
using Pose = array<int,3>;                 // top, east, south
using Row = array<int,10>;
enum { E, S, W, N };
int step_pose[24][4], compose[24][24], inverse_pose[24];

Pose roll(Pose p, int d) {
    auto [t,e,s] = p;
    if (d == E) return {7-e,t,s};
    if (d == S) return {7-s,e,t};
    if (d == W) return {e,7-t,s};
    return {s,e,7-t};
}

void setup() {
    vector<Pose> g{{1,2,3}};
    auto index = [&](Pose p) { return int(find(g.begin(),g.end(),p)-g.begin()); };
    for (int i=0; i<int(g.size()); ++i) {
        for (int d=0; d<4; ++d) {
            Pose p = roll(g[i],d);
            int j = index(p);
            if (j == int(g.size())) g.push_back(p);
            step_pose[i][d] = j;
        }
    }
    assert(g.size()==24);
    for (int i=0; i<24; ++i) {
        // Apply first word i, then word j, by relabeling the six faces.
        auto [t,e,s] = g[i];
        int f[] = {0,t,e,s,7-s,7-e,7-t};
        for (int j=0; j<24; ++j) {
            auto [u,v,w] = g[j];
            int k = index({f[u],f[v],f[w]});
            assert(k<24);
            compose[i][j] = k;
            if (k==0) inverse_pose[i] = j;
        }
    }
}

// A matching assigns to each seam column its partner or -1. An entry in
// its table records the transformation starting from each occupied column.
struct Term { Row pose; Count weight; };
using Table = map<Row,vector<Term>>;
struct Half {
    int n, cells, delta[4];
    int incident[50] = {};
    Count covers = 0;
    // A compact key uses nine bits per path, four for the partner and
    // five for the roll product. Each matched pair occurs only once.
    unordered_map<uint64_t,Count> freq;

    explicit Half(int side) : n(side), cells(n*n/2), delta{1,n,-1,-n} {}

    void record() {
        int used=0, visited=0;
        uint64_t key=0;
        for (int a=0; a<n; ++a) {
            int v=cells-n+a;
            if ((used>>a & 1) || !(incident[v] & (1<<S))) continue;
            int incoming=S, pose=0;
            while (true) {
                ++visited;
                int bit = incident[v] ^ (1<<incoming);
                int d = bit==1 ? E : bit==2 ? S : bit==4 ? W : N;
                if (d==S && v>=cells-n) break;
                pose = step_pose[pose][d];
                v += delta[d];
                incoming = (d+2)%4;
            }
            int b = v-(cells-n);
            assert(a<b && !(used>>b & 1));
            used |= (1<<a) | (1<<b);
            key = (key<<9) | (b<<5) | pose;
        }
        // An unvisited cell is in a separate closed component.
        if (visited==cells) {
            ++covers;
            ++freq[(key<<n) | used];
        }
    }

    void enumerate(int v=0) {
        if (v==cells) { record(); return; }
        bool left = v%n && (incident[v-1] & (1<<E));
        bool up = v>=n && (incident[v-n] & (1<<S));
        for (int right=0; right<=int(v%n<n-1); ++right) {
            int down = 2-left-up-right;
            if (down<0 || down>1) continue;
            incident[v] = (left<<W) | (up<<N) | (right<<E) | (down<<S);
            enumerate(v+1);
        }
    }

    void expand(Table& top, Table& bottom) const {
        // A half turn changes E,S,W,N to W,N,E,S. Compute the induced
        // map on rotations by extending representative words one roll.
        int turned[24];
        fill(turned,turned+24,-1);
        turned[0]=0;
        for (int i=0; i<24; ++i) for (int d=0; d<4; ++d) {
            int &j=turned[step_pose[i][d]];
            assert(turned[i]>=0);
            int k=step_pose[turned[i]][(d+2)%4];
            assert(j==-1 || j==k);
            j=k;
        }
        for (auto [code,wt]:freq) {
            uint64_t key = code>>n;
            int mask = code & ((1<<n)-1);
            Row p,q,f{},g{};
            p.fill(-1); q.fill(-1);
            // Read from the high end, pairing the first remaining port.
            int ends=0;
            for (int i=0; i<n; ++i) if (mask>>i & 1) ++ends;
            int shift=9*(ends/2-1);
            for (int a=0; a<n; ++a) if (mask>>a & 1) {
                int b=(key>>(shift+5)) & 15, r=(key>>shift) & 31;
                shift-=9;
                assert(a<b && b<n && (mask>>b & 1) && r<24);
                mask ^= (1<<a) | (1<<b);
                p[a]=b; p[b]=a;
                f[a]=r; f[b]=inverse_pose[r];
                int u=n-1-a, v=n-1-b;
                q[u]=v; q[v]=u;
                int s=compose[step_pose[0][S]][turned[r]];
                g[u]=step_pose[s][N]; g[v]=inverse_pose[g[u]];
            }
            assert(mask==0 && shift==-9);
            top[p].push_back({f,wt});
            bottom[q].push_back({g,wt});
        }
    }
};

void count(int n, Count expect, Count restored) {
    Half half(n);
    half.enumerate();
    Table top,bottom;
    half.expand(top,bottom);
    Count all=0, good=0;
    for (const auto& [p,t]:top) for (const auto& [q,b]:bottom) {
        bool agree=true;
        int first=-1, ports=0;
        for (int i=0; i<n; ++i) {
            if ((p[i]<0)!=(q[i]<0)) agree=false;
            if (p[i]>=0) { first=i; ++ports; }
        }
        if (!agree) continue;
        int v=first, k=0;
        Row order{};
        do {
            order[k++]=v;
            order[k++]=p[v];
            v=q[p[v]];
        } while (v!=first);
        if (k!=ports) continue;           // several disjoint cycles
        // Follow the resulting cycle, always starting in the top half.
        // Each ordered pair of covers determines one edge set.
        for (const Term& a:t) {
            Count hits=0, ways=0;
            for (const Term& z:b) {
                int r=0;
                for (int j=0; j<k; j+=2) {
                    r=compose[r][a.pose[order[j]]];
                    r=compose[r][z.pose[order[j+1]]];
                }
                ways+=z.weight;
                if (r==0) hits+=z.weight;
            }
            all+=a.weight*ways;
            good+=a.weight*hits;
        }
    }
    cout<<n<<" "<<half.covers<<" "<<half.freq.size()<<" "<<all<<" "<<good<<endl;
    assert(all==expect && good==restored);
}

int main() {
    setup();
    cout<<"side half_covers distinct_summaries grid_cycles pose_restored"<<endl;
    count(2,1,0);
    count(4,6,2);
    count(6,1072,134);
    count(8,4638576,422242);
    count(10,467260456608ULL,39351741716ULL);
}
