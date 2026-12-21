// 案件用 path.cpp の軸平行境界箱による探索を、全受音履歴の出力に対応。
// Python の mesh_method と同じパッチ順で同距離の競合を解消する。
#include <algorithm>
#include <cmath>
#include <limits>
#include <vector>

namespace {
using std::min;
using std::max;
struct V {
    double a[3];
    double operator[](int i) const { return a[i]; }
};
V operator+(V a,V b) { return {a[0]+b[0],a[1]+b[1],a[2]+b[2]}; }
V operator-(V a,V b) { return {a[0]-b[0],a[1]-b[1],a[2]-b[2]}; }
V operator*(V a,double s) { return {a[0]*s,a[1]*s,a[2]*s}; }
// NumPy の einsum と norm は加算順が異なる。積和融合を無効にしてビルド。
double dot(V a,V b) { return (a[0]*b[0]+a[2]*b[2])+a[1]*b[1]; }
double norm(V a) { return std::sqrt((a[0]*a[0]+a[1]*a[1])+a[2]*a[2]); }
struct Edge { double x,y,X,Y; };
struct Patch {
    V orig,n,u,v,lo,hi;
    double d;
    int start,count,idx,face;
};
constexpr double inf = std::numeric_limits<double>::infinity();
struct Hit { double dist=inf; int id=-1; V pt{}; };
struct Node {
    V lo,hi;
    int start,end,left=-1,right=-1;
    double entry(V o,V inv) const {
        double near_t=0,far_t=inf;
        for(int k=0;k<3;k++) {
            if(std::isinf(inv[k])) {
                if(o[k]<lo[k] || o[k]>hi[k]) return inf;
                continue;
            }
            double a=(lo[k]-o[k])*inv[k], b=(hi[k]-o[k])*inv[k];
            near_t=max(near_t,min(a,b));
            far_t=min(far_t,max(a,b));
        }
        return near_t<=far_t ? near_t : inf;
    }
};

struct Scene {
    std::vector<Patch> patches;
    std::vector<Node> tree;
    const Edge *edges;
    int build(int a,int b) {
        int id=tree.size();
        Node n={patches[a].lo,patches[a].hi,a,b};
        tree.push_back(n);
        for(int i=a+1;i<b;i++) for(int k=0;k<3;k++) {
            n.lo.a[k]=min(n.lo[k],patches[i].lo[k]);
            n.hi.a[k]=max(n.hi[k],patches[i].hi[k]);
        }
        if(b-a>4) {
            V size=n.hi-n.lo;
            int k=size[1]>size[0]?1:0;
            if(size[2]>size[k]) k=2;
            int m=(a+b)/2;
            auto it=patches.begin();
            std::nth_element(it+a,it+m,it+b,[k](const Patch& x,const Patch& y){
                return x.lo[k]+x.hi[k]<y.lo[k]+y.hi[k];
            });
            n.left=build(a,m);
            n.right=build(m,b);
        }
        tree[id]=n;
        return id;
    }
    void search(int id,V o,V d,V inv,int ignore,bool both,Hit& best) const {
        const Node& n=tree[id];
        if(n.left>=0) {
            int l=n.left,r=n.right;
            double dl=tree[l].entry(o,inv),dr=tree[r].entry(o,inv);
            if(dl>dr) { std::swap(dl,dr); std::swap(l,r); }
            if(dl!=inf && dl<=best.dist+1e-7) search(l,o,d,inv,ignore,both,best);
            if(dr!=inf && dr<=best.dist+1e-7) search(r,o,d,inv,ignore,both,best);
            return;
        }
        for(int i=n.start;i<n.end;i++) {
            const Patch& p=patches[i];
            double denom=dot(d,p.n);
            if(both ? (i==ignore || denom==0) : denom>=0) continue;
            double t=-(dot(o,p.n)+p.d)/denom;
            if(t<=0 || t>best.dist+1e-7) continue;
            V pt=o+d*t;
            bool skip=false;
            for(int k=0;k<3;k++) skip|=pt[k]<p.lo[k] || pt[k]>p.hi[k];
            if(skip) continue;
            V rel=pt-p.orig;
            double x=dot(rel,p.u),y=dot(rel,p.v);
            bool inside=false;
            for(int j=p.start;j<p.start+p.count;j++) {
                const Edge& e=edges[j];
                if((e.y>y)!=(e.Y>y) && x<e.x+(y-e.y)*(e.X-e.x)/(e.Y-e.y)) inside=!inside;
            }
            if(!inside) continue;
            double dist=norm(pt-o);
            if(best.id<0 || dist<best.dist || (dist==best.dist && p.idx<patches[best.id].idx))
                best={dist,i,pt};
        }
    }
};
}

#ifdef _WIN32
#define EXPORT __declspec(dllexport)
#else
#define EXPORT
#endif

// 入出力は呼出側が所有。作業領域も呼出単位で、別音源や別モデルと共有しない。
extern "C" EXPORT int trace_v1(int np,const double *a,const Edge *edges,int both,
    int count,const V *dirs,const V *source,int nr,const V *rec,int limit,double radius,
    double maxlen,double *out,int capacity,int *walls,int wall_capacity,int *stats) try {
    Scene scene;
    scene.edges=edges;
    for(int i=0;i<np;i++,a+=22) {
        Patch p{};
        for(int k=0;k<3;k++) {
            p.orig.a[k]=a[k]; p.n.a[k]=a[k+3]; p.u.a[k]=a[k+6]; p.v.a[k]=a[k+9];
            p.lo.a[k]=a[k+12]-1e-6; p.hi.a[k]=a[k+15]+1e-6;
        }
        p.d=a[18]; p.start=int(a[19]); p.count=int(a[20]); p.idx=i; p.face=int(a[21]);
        scene.patches.push_back(p);
    }
    scene.build(0,np);
    int total=0,offset=0;
    std::vector<int> path(limit);
    for(int i=0;i<count;i++) {
        V o=*source,d=dirs[i];
        double dist=0;
        int last=-1;
        for(int k=0;k<=limit;k++) {
            V inv={1/d[0],1/d[1],1/d[2]};
            Hit h;
            scene.search(0,o,d,inv,last,both,h);
            // 元コード649～669行。次に当たる壁を追加する前に保存。直接音は長さ0。
            for(int j=0;j<nr;j++) {
                V v=rec[j]-o;
                double proj=dot(d,v),along=min(max(0.,proj),h.dist);
                if(dist+along-radius>maxlen || norm(o+d*along-rec[j])>radius) continue;
                if(total>=capacity || k>wall_capacity-offset) return -1;
                V perp=v-d*proj;
                double half=std::sqrt(max(0.,radius*radius-dot(perp,perp)));
                double chord=max(0.,min(proj+half,h.dist)-max(proj-half,0.));
                double *r=out+9*total++;
                r[0]=i; r[1]=j; r[2]=k; r[3]=offset; r[4]=dist+along; r[5]=chord;
                r[6]=d[0]; r[7]=d[1]; r[8]=d[2];
                std::copy_n(path.begin(),k,walls+offset);
                offset+=k;
            }
            if(h.id<0) { stats[2]++; break; }
            dist+=h.dist;
            if(dist-radius>maxlen) { stats[0]++; break; }
            if(k==limit) { stats[1]++; break; }
            const Patch& p=scene.patches[h.id];
            last=h.id;
            path[k]=p.face;
            o=h.pt;
            V dir=d-p.n*(2*dot(d,p.n));
            double len=norm(dir);
            for(int j=0;j<3;j++) d.a[j]=dir[j]/len;
        }
    }
    return total;
} catch(...) { return -2; }
