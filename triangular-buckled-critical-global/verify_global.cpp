
// Compact pole-removed Ewald interval certificate for the triangular Mie parameter curve.
// Directed binary64 interval arithmetic; compile with -fno-fast-math -ffp-contract=off.
#include <algorithm>
#include <array>
#include <cassert>
#include <cmath>
#include <cstdio>
#include <initializer_list>
#include <limits>
using std::array;

static_assert(std::numeric_limits<double>::is_iec559);
struct I {
    double l,h;
    I(double x=0):l(x),h(x){}
    I(double l_,double h_):l(l_),h(h_){assert(l_<=h_);}
};
double dn(double x){return std::nextafter(x,-INFINITY);}
double up(double x){return std::nextafter(x,INFINITY);}
I operator+(I a,I b){return{dn(a.l+b.l),up(a.h+b.h)};}
I operator-(I a){return{-a.h,-a.l};}
I operator-(I a,I b){return a+(-b);}
I operator*(I a,I b){
    double x=a.l*b.l,y=a.l*b.h,z=a.h*b.l,w=a.h*b.h;
    return{dn(std::min({x,y,z,w})),up(std::max({x,y,z,w}))};
}
I operator/(I a,I b){
    assert(b.l>0 || b.h<0);
    return a*I(dn(1/b.h),up(1/b.l));
}
I ipow(I a,int n){I y(1);for(int j=0;j<n;++j)y=y*a;return y;}
I isqrt(I a){assert(a.l>0);return{dn(sqrt(a.l)),up(sqrt(a.h))};}
I rat(int p,int q){return I(p)/I(q);}
#include <vector>
#include <cfenv>
#include <map>
#include <limits>

I exp_point(double x){
    assert(-2000<x && x<700);
    constexpr double ln=0.6931471805599453;
    int j=std::lround(x/ln);
    double y=x-j*ln;
    assert(std::abs(y)<.35);
    static const auto a=[](){array<double,17> a;a[0]=1;
        for(int k=1;k<=16;k++)a[k]=a[k-1]/k;return a;}();
    double f=a[16];
    for(int k=15;k>=0;k--)f=f*y+a[k];
    // Generation of y and Horner evaluation have error less than 5e-11 before scaling.
    auto x0=dn(f-2e-12),x1=up(f+2e-12);
    return{std::max(0.,dn(std::ldexp(x0,j))),up(std::ldexp(x1,j))};
}
I expi(I x){return{exp_point(x.l).l,exp_point(x.h).h};}
I sqi(I a){
    if(a.l>=0||a.h<=0)return a*a;
    double x=std::max(std::abs(a.l),std::abs(a.h));return{0,up(x*x)};
}
I abs_i(I a){if(a.l>=0)return a;if(a.h<=0)return -a;return{0,std::max(-a.l,a.h)};}


constexpr int N=24;
const I O=1,L3(dn(1.0986122886681098),up(1.0986122886681098));
I log1(I x){
    I v=(x-O)/(x+O), vv=sqi(v), term=v, sum=0;
    for(int k=0;k<32;++k){sum=sum+term/I(2*k+1);term=term*vv;}
    return I(2)*sum+I(-1e-28,1e-28);
}
I lograt(int p,int q){
    int j=0;
    while(p>=2*q){q*=2;++j;}
    while(p<q){p*=2;--j;}
    static I ln2=log1(I(2));
    return I(j)*ln2+log1(rat(p,q));
}
struct D{I x,y;D(double x=0):x(x),y(0){}D(I x,I y=I(0)):x(x),y(y){}};
D operator+(D a,D b){return{a.x+b.x,a.y+b.y};}
D operator-(D a){return{-a.x,-a.y};}
D operator-(D a,D b){return a+(-b);}
D operator*(D a,D b){return{a.x*b.x,a.y*b.x+a.x*b.y};}
D operator/(D a,D b){I x=a.x/b.x;return{x,(a.y-x*b.y)/b.x};}
D expd(D a){I x=expi(a.x);return{x,x*a.y};}
struct Hurwitz{
    array<I,N+1> l;
    Hurwitz(int p,int q){for(int j=0;j<=N;++j)l[j]=lograt(j*q+p,q);}
    D calc(D s){
        D out=0;for(int j=0;j<N;++j)out=out+expd(-s*D(l[j]));
        out=out+expd((D(1)-s)*D(l[N]))/(s-D(1))+expd(-s*D(l[N]))/D(2);
        const array<I,6> b={rat(1,6),rat(-1,30),rat(1,42),rat(-1,30),rat(5,66),rat(-691,2730)};
        D p=1;I fact=1;
        for(int k=1;k<=12;k++){
            fact=fact*I(k);
            if(k%2==0)out=out+D(b[k/2-1]/fact)*p*expd((D(1-k)-s)*D(l[N]));
            p=p*(s+D(k-1));
        }
        I j0=expi((I(-11)-s.x)*l[N])/(s.x+I(11)),j1=j0*(l[N]+O/(s.x+I(11)));
        I co=I(4)/ipow(I(6),12),val=co*p.x*j0,der=co*(p.y*j0+p.x*s.y*j1);
        out.x=out.x+I(-val.h,val.h);
        double m=std::max(std::abs(der.l),std::abs(der.h));
        out.y=out.y+I(-m,m);
        return out;
    }
}zeta1(1,1),za(1,3),zb(2,3);
D Z(D u){return D(6)*zeta1.calc(u)*expd(D(-L3)*u)*(za.calc(u)-zb.calc(u));}
D E(D u){return (D(1)-expd(D(-L3)*u))*Z(u);}
D H(D x){return (D(3)*x+D(2))*Z(x/D(2))/E(x/D(2)+D(1));}
D J(D x){return (x+D(2))*E(x/D(2)+D(2))/E(x/D(2)+D(1));}
D NN(D x){return J(x)*J(x+D(2));}
I intersection(I a,I b){return {std::max(a.l,b.l),std::min(a.h,b.h)};}
I G(I p,I q){return (H(D(p)).x-H(D(q)).x)*(J(D(p)).x-J(D(q)).x)/sqi(p-q)-rat(4,3);}
struct Point{I h,j;};
Point pt(double b){return{H(D(b)).x,J(D(b)).x};}
std::map<double,std::pair<double,double>> roots;
std::pair<double,double> root(double q){
    auto f=roots.find(q);if(f!=roots.end())return f->second;
    double a=q,b=200.;
    auto Q=pt(q);
    auto sg=[&](double p){auto P=pt(p);return (P.h-Q.h)*(P.j-Q.j)/sqi(I(p)-I(q))-rat(4,3);};
    if(q>=4.36838){a=q; b=4.369;return roots[q]={a,b};}
    assert(sg(b).l>0);
    for(int i=0;i<35;i++){
        double c=(a+b)/2;auto g=sg(c);
        if(g.h<0)a=c;else if(g.l>0)b=c;
        else {
            double d=std::max(1e-7,(b-a)/128.);
            auto l=sg(std::max(c-d,q+1e-8)),r=sg(c+d);
            if(c-d>q && l.h<0 && r.l>0){a=c-d;b=c+d;}
            break;
        }
        if(b-a<1e-7)break;
    }
    return roots[q]={a,b};
}
std::pair<I,I> means(I p,I q){
    I d=p-q;
    if(d.l>.060){
        return{(J(D(p)).x-J(D(q)).x)/d,(NN(D(p)).x-NN(D(q)).x)/d};
    }
    I a=0,b=0;
    constexpr int Q=192;
    for(int i=0;i<Q;++i){
        // Convex interpolation is monotonic in both endpoints and in t when p>=q.
        I l=rat(i,Q),h=rat(i+1,Q);
        I v=(O-I(l.l))*I(q.l)+I(l.l)*I(std::max(p.l,q.l));
        I w=(O-I(h.h))*I(q.h)+I(h.h)*I(std::max(p.h,q.h));
        I u(v.l,w.h);
        a=a+J(D(u,I(1))).y/I(Q);
        b=b+NN(D(u,I(1))).y/I(Q);
    }
    return{a,b};
}
I shape(I p,I q){
    auto [j,n]=means(p,q);j=intersection(j,I(.970,1.314));
    return (p-I(7)*q-I(6))/I(96)+j*H(D(q)).x/I(64)+J(D(q)).x/(I(16)*j)-I(11)*n/(I(432)*sqi(j));
}

constexpr int RR=24;
std::map<int,long long> mom;
std::map<int,I> logs;
I Amom(I u){
    I x=0;
    for(auto [k,n]:mom)if(n)x=x+I(n)*expi(-logs[k]*u)/I(8);
    I t=I(16)/I(3)/sqi(I(RR));
    return x+I(-t.h,t.h);
}
I angle(I p,I q){
    I k=shape(p,q),d=p-q,r=(p+I(2))/I(2),s=(q+I(2))/I(2);
    auto [j,n]=means(p,q);j=intersection(j,I(.970,1.314));
    I B=p*d*j/I(48),Aa=p*d/I(12),C=-p*d*n/I(288);
    I D=0;
    I Hp=H(::D(p)).x,Hq=H(::D(q)).x;
    D=p*(Hq/(I(3)*q+I(2))*(expi(L3*(I(2)-s))-O)-Hp/(I(3)*p+I(2))*(expi(L3*(I(2)-r))-O))/I(8);
    I AP=p/(I(2)*isqrt(I(2)))*((p+I(2))*Amom(r+O)/E(::D(r)).x-(q+I(2))*Amom(s+O)/E(::D(s)).x);
    I alpha=sqi(Aa)/(I(4)*B), w=I(256), den=-I(324)*C+D*w;
    if(den.l<=0)return I(-INFINITY,INFINITY);
    return I(6)*p*d*k+alpha*D*w/(I(216)*B)-sqi(AP)*w/den;
}
struct Info{long ok=0;int depth=0;double margin=INFINITY;};
void scan(double a,double b,int mode,int d,Info& out){
    auto [lo0,hi0]=root(a);auto [lo1,hi1]=root(b);
    I q(a,b),p(lo1,hi0);
    I x=mode==2?angle(p,q):shape(p,q)*(mode==1?I(1):I(-1));
    if(mode==2)x=-x;
    if(x.l>0){out.ok++;out.depth=std::max(out.depth,d);out.margin=std::min(out.margin,x.l);return;}
    if(d==18){
        printf("fail %.14g %.14g p [%.14g %.14g], mode %d, %.14g %.14g\n",a,b,p.l,p.h,mode,x.l,x.h);std::abort();
    }
    double m=(a+b)/2;
    scan(a,m,mode,d+1,out);scan(m,b,mode,d+1,out);
}

void diagonal_cap(){
    I q(dn(4.35),up(4.36843)),p(dn(4.35),up(4.39));
    assert(root(q.l).second<p.h);
    double jl=INFINITY,jh=-INFINITY,nl=INFINITY,nh=-INFINITY;
    for(int k=0;k<128;k++){
        const double a=(k==0)?p.l:dn(4.35+0.04*k/128);
        const double b=(k==127)?p.h:up(4.35+0.04*(k+1)/128);
        I x(a,b);
        I j=J(D(x,I(1))).y,n=NN(D(x,I(1))).y;
        jl=std::min(jl,j.l);jh=std::max(jh,j.h);nl=std::min(nl,n.l);nh=std::max(nh,n.h);
    }
    I j(jl,jh),n(nl,nh);
    I Hq(H(D(I(q.l))).x.l,H(D(I(q.h))).x.h),Jq(J(D(I(q.l))).x.l,J(D(I(q.h))).x.h);
    I v=(p-I(7)*q-I(6))/I(96)+j*Hq/I(64)+Jq/(I(16)*j)-I(11)*n/(I(432)*sqi(j));
    assert(v.h<0);printf("diagonal cap q>=4.35, signed coefficient [%g,%g]\n",v.l,v.h);
}
int main(int argc,char**argv){
    assert(std::fegetround()==FE_TONEAREST);
    assert(G(I(120),rat(203,100)).h<0 && G(I(5),I(4)).l>0 && H(D(I(4),I(1))).y.h<.610);
    assert(G(I(4.369),I(4.36838)).l>0);
    for(int a=-RR;a<=RR;++a)for(int b=-RR;b<=RR;++b)if((a||b)&&std::abs(a+b)<=RR){
        int g=((a-b)%3+3)%3, k=a*a+a*b+b*b;long long v=2*a+b;
        mom[k]+=(g==1?1:g==2?-1:0)*v*v*v;
    }
    for(auto [k,v]:mom)logs[k]=lograt(k,1);
    diagonal_cap();
    int start=argc>1?std::atoi(argv[1]):1,stop=argc>2?std::atoi(argv[2]):3;
    for(int mode=start;mode<=stop;mode++){
        double a=mode==1?dn(2.03):mode==2?3.:dn(3.11),b=mode==1?3.:mode==2?up(3.11):up(4.35);
        int M=mode==1?64:mode==2?16:128;Info o;
        for(int i=0;i<M;++i)scan(a+(b-a)*i/M,i==M-1?b:a+(b-a)*(i+1)/M,mode,0,o);
        printf("mode %d covered %ld leaves, depth %d, margin %.12g, roots %zu\n",mode,o.ok,o.depth,o.margin,roots.size());
    }
}
