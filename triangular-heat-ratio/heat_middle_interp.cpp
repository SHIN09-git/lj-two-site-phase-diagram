// Work on the semialgebraic radial subdivision of Gamma--M--K.
#define main local_window_entry
#include "../rectangular-inplane-window/window_bounds.cpp"
#undef main
#include <vector>
#include <map>
#include <tuple>

const I PPI(dn(3.141592653589793),up(3.141592653589793));
const I SQ= isqrt(I(3))/I(2);
const int R=9;

struct Atom {int m,n,Q;I ck,sk;};
std::vector<Atom> atoms;
int nq=R*R;
I pi0(){return PPI;}
double norm_upper(I a){return std::max(std::abs(a.l),std::abs(a.h));}
I cube(I a){return a*a*a;}
I sq(I a){
    if(a.l>=0 || a.h<=0)return a*a;
    double d=norm_upper(a);return{0,up(d*d)};
}
I symmetric_up(I a){return{-a.h,a.h};}
I tail(I q,int k){
    int j=R+1, Q=(3*j*j+3)/4;
    // Strictly less than 1/2 ratio thereafter, for k<=3, q<=3/5.
    assert(k<=3 && q.h<=up(.600000000000001));
    return I(12)*ipow(I(j),1+2*k)*ipow(I(q.h),Q);
}
array<I,2> trig(double x){
    // Reduce by an integral multiple of 2pi, and use Taylor with Lagrange remainder.
    long j=std::lround(x/(2*3.141592653589793));
    I z=I(x)-I(2*j)*PPI;
    assert(norm_upper(z)<3.142);
    I Z=sq(z),p=1,a=1,b=z,c=z;
    for(int n=1;n<=16;n++){
        a=-(a*Z)/I((2*n-1)*(2*n));
        b=-(b*Z)/I((2*n)*(2*n+1));
        p=p+a;c=c+b;
    }
    // 3.142^33/33! < 1e-20; using 1e-18 as a conservative remainder.
    I e(dn(-1e-18),up(1e-18));
    return {p+e,c+e};
}
array<I,2> kernels(I z){
    double c=(z.l+z.h)*.5,maxz=norm_upper(z);
    I f,g;
    if(std::abs(c)<=1.25){
        I Z=sq(I(c)),a=rat(1,2),b=rat(-1,6);
        f=a;g=b;
        for(int j=1;j<=10;j++){
            a=-(a*Z)/I((2*j+1)*(2*j+2));
            b=-(b*Z)/I((2*j+2)*(2*j+3));
            f=f+a;g=g+b;
        }
        I e(dn(-1e-19),up(1e-19));
        f=f+e;g=g+e;
    }else{
        auto x=trig(c);
        f=(I(1)-x[0])/sq(I(c));
        g=(x[1]-I(c))/cube(I(c));
    }
    I eps=I(std::max(up(c-z.l),up(z.h-c)));
    I a=eps*I(std::min(rat(1,6).h,(I(maxz)/I(12)).h));
    I b=eps*I(std::min(rat(1,24).h,(I(maxz)/I(60)).h));
    return {f+symmetric_up(a),g+symmetric_up(b)};
}
I mean(double x){
    I q(x), S=0,U=0;
    array<I,R*R+1> pw;pw[0]=1;
    for(int j=1;j<=nq;j++)pw[j]=pw[j-1]*q;
    for(auto v:atoms)if(v.Q%3){
        S=S+I(2)*pw[v.Q];
        U=U+I(2*v.Q)*pw[v.Q];
    }
    S=S+I(0,tail(q,0).h);U=U+I(0,tail(q,1).h);
    return U/S;
}
struct Qbox {
    I q,nu;
    std::vector<I> c;
    I e;
    Qbox(I Q):q(Q){
        I a=mean(q.l),b=mean(q.h);nu=I(a.l,b.h);
        assert(nu.l>1 && nu.h<3);
        array<I,R*R+1> pw;pw[0]=1;
        for(int j=1;j<=nq;j++)pw[j]=pw[j-1]*q;
        for(auto v:atoms)c.push_back(I(2)*(I(v.Q)-nu)*pw[v.Q]);
        // |Q-nu| <=4Q, each bracket <=64*j^3 in absolute value.
        int j=R+1,Q0=(3*j*j+3)/4;
        e=I(3072)*ipow(I(j),6)*ipow(I(q.h),Q0);
    }
};
// Vertex rays: Gamma -> M or midpoint(Gamma,K), and K -> M or midpoint.
I slope_angle(Atom v,I s,bool K){
    I b=rat(-2*v.m+v.n,3);
    return PPI*((K?rat(v.m-2*v.n,3):I(v.m))+b*s);
}
I score(const Qbox& q,I r,I s,bool K){
    I H=0;
    for(size_t j=0;j<atoms.size();j++){
        auto v=atoms[j];
        I L=slope_angle(v,s,K);
        auto f=kernels(r*L);
        I F=sq(L)*f[0];
        if(K)F=v.ck*F+v.sk*r*cube(L)*f[1];
        H=H+q.c[j]*F;
    }
    return H;
}
std::map<double,Qbox> point_q;
std::map<double,array<I,3>> point_m;
array<I,3> raw_m(double x){
    auto hit=point_m.find(x);
    if(hit!=point_m.end())return hit->second;
    I q(x), S=0;
    array<I,3> U{};
    array<I,R*R+1> pw;pw[0]=1;
    for(int j=1;j<=nq;j++)pw[j]=pw[j-1]*q;
    for(auto v:atoms)if(v.Q%3){
        I b=I(2)*pw[v.Q];S=S+b;
        for(int k=0;k<3;k++){b=b*I(v.Q);U[k]=U[k]+b;}
    }
    S=S+I(0,tail(q,0).h);
    for(int k=0;k<3;k++)U[k]=(U[k]+I(0,tail(q,k+1).h))/S;
    point_m[x]=U;
    return U;
}
array<I,3> derivatives(const Qbox& q,I r,I s,bool K) {
    auto a=raw_m(q.q.l),b=raw_m(q.q.h);
    I u(q.nu),v(a[1].l,b[1].h),w(a[2].l,b[2].h);
    I var=v-sq(u),third=w-I(3)*u*v+I(2)*ipow(u,3);
    I h(r.h);
    array<I,3> D{};
    array<I,R*R+1> pw;pw[0]=I(1)/sq(q.q);
    for(int j=1;j<=nq;j++)pw[j]=pw[j-1]*q.q;
    for(size_t j=0;j<atoms.size();j++){
        auto k=atoms[j];int Q=k.Q;
        I cc=I(2)*pw[Q]*(I(Q*(Q-1))*(I(Q)-u)-I(2*Q-1)*var-third);
        I L(norm_upper(slope_angle(k,s,K))),ld=PPI*I(std::abs(-2*k.m+k.n))/I(3);
        I abs_c(norm_upper(q.c[j]));
        D[0]=D[0]+I(norm_upper(cc))*(sq(L)/I(2)+h*cube(L)/I(6));
        D[1]=D[1]+abs_c*(ipow(L,4)/I(6)+h*ipow(L,5)/I(60));
        D[2]=D[2]+abs_c*sq(ld)*(I(1)+I(5)*h*L/I(3)+sq(h*L)/I(3)+cube(h*L)/I(60));
    }
    return D;
}
struct Work{
    long nodes=0, leaves=0,splits[3]={0,0,0};
    double min=INFINITY;
    int depth=0;
    std::map<std::tuple<double,double,double>,I> corners;
};
I value(double q,double r,double s,bool K,Work& w){
    auto t=std::make_tuple(q,r,s);
    auto it=w.corners.find(t);
    if(it!=w.corners.end())return it->second;
    auto qt=point_q.find(q);
    if(qt==point_q.end())qt=point_q.emplace(q,Qbox(I(q))).first;
    I z=score(qt->second,I(r),I(s),K);
    w.corners.emplace(t,z);return z;
}
void walk(const Qbox& q,I r,I s,bool K,int d,Work& w){
    ++w.nodes;w.depth=std::max(d,w.depth);
    double L=INFINITY;
    for(double a:{q.q.l,q.q.h})for(double b:{r.l,r.h})for(double c:{s.l,s.h})
        L=std::min(L,value(a,b,c,K,w).l);
    auto ds=derivatives(q,r,s,K);
    array<I,3> h={I(q.q.h)-I(q.q.l),I(r.h)-I(r.l),I(s.h)-I(s.l)};
    for(int j=0;j<3;j++)ds[j]=ds[j]*sq(h[j])/I(8);
    I low=I(L)-ds[0]-ds[1]-ds[2]-q.e;
    if(low.l>0){w.leaves++;w.min=std::min(w.min,low.l);return;}
    assert(d<32);
    double a=ds[0].h,b=ds[1].h,c=ds[2].h;
    if(a>=b && a>=c){
       ++w.splits[0];
       double m=(q.q.l+q.q.h)*.5;
       walk(Qbox(I(q.q.l,m)),r,s,K,d+1,w);
       walk(Qbox(I(m,q.q.h)),r,s,K,d+1,w);
    }else if(b>=c){
       ++w.splits[1];
       double m=(r.l+r.h)*.5;
       walk(q,I(r.l,m),s,K,d+1,w);walk(q,I(m,r.h),s,K,d+1,w);
    }else{
       ++w.splits[2];
       double m=(s.l+s.h)*.5;
       walk(q,r,I(s.l,m),K,d+1,w);walk(q,r,I(m,s.h),K,d+1,w);
    }
}
int main(){
    for(int m=0;m<=R;m++)for(int n=-R;n<=R;n++){
       if((!m&&n<=0)||std::max({m,std::abs(n),std::abs(m-n)})>R)continue;
       int Q=m*m-m*n+n*n,a=(m+n)%3;
       if(a<0)a+=3;
       assert(Q>0 && Q<=nq);
       I c=(a?I(-.5):I(1)),s=(a==1?SQ:(a==2?-SQ:I(0)));
       atoms.push_back({m,n,Q,c,s});
    }
    assert(atoms.size()==size_t(3*R*(R+1)/2));
    for(bool K:{false,true}){
       Work w;
       walk(Qbox(I(rat(2,5).l,rat(3,5).h)),I(0,1),I(0,1),K,0,w);
       printf("anchor %s: %ld leaves, %ld nodes, depth %d, normalized signed sum >= %.12g, splits [%ld,%ld,%ld]\n",
              K?"K":"Gamma",w.leaves,w.nodes,w.depth,w.min,w.splits[0],w.splits[1],w.splits[2]);std::fflush(stdout);
    }
}
