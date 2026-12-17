// Reuse the independently verified interval sums and tails, not the prior shape restriction.
#define main local_window_entry
#include "../rectangular-inplane-window/window_bounds.cpp"
#undef main
#include <map>
#include <tuple>

struct V {int x,y;};
const V rays[]={{0,1},{1,0},{1,1},{2,1},{1,2},{3,1},{3,2},{2,3},{4,1},{4,3},{5,2},{5,3},{6,1},{6,5},{7,3},{7,4},{8,3},{8,5}};

I test(H x,V e,V p) {
    const int a=e.x*e.x,b=e.y*e.y,c=p.x*p.x,d=p.y*p.y;
    return (I(a*c)*x[LX].x+I(b*c)*x[TX].x+I(a*d)*x[TY].x+I(b*d)*x[LY].x
              +I(2*e.x*e.y*p.x*p.y)*x[C].x)/I((a+b)*(c+d));
}

struct W {
    int boxes=0, maxdepth=0;
    double margin=INFINITY, min_slope=INFINITY;
    std::map<std::tuple<int,int,int,int>,int> count;
};
void prove(double a,double b,int depth,W& w) {
    assert(a<b && depth<=18);
    I h(a,b);
    Raw z=forces(h,48);
    if(z.b[EX].x.h<0){
        D t=z.a[EX]/z.b[EX];
        if(t.x.l>0) {
            H u=at(z,t);
            for(V e:rays)for(V p:rays){
                I q=test(u,e,p), s=test(z.b,e,p);
                if(q.h<0 && s.l>0) {
                    ++w.boxes;w.maxdepth=std::max(w.maxdepth,depth);
                    w.margin=std::min(w.margin,-q.h);
                    w.min_slope=std::min(w.min_slope,s.l);
                    w.count[{e.x,e.y,p.x,p.y}]++;
                    return;
                }
            }
        }
    }
    double m=(a+b)*.5;
    prove(a,m,depth+1,w);
    prove(m,b,depth+1,w);
}

int main() {
    W w;
    I lo=rat(253,250),hi=rat(7,5);
    prove(lo.l,hi.h,0,w);
    printf("closed shape strip: %d interval boxes, max depth %d, gap >= %.12g, downhill slope >= %.12g\n",
           w.boxes,w.maxdepth,w.margin,w.min_slope);
    for(auto [k,c]:w.count){
        auto [a,b,p,q]=k;
        printf("e=(%d,%d), polarization=(%d,%d): %d boxes\n",a,b,p,q,c);
    }
}
