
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
    // Generation of y and Horner evaluation have error less than 2e-12 before scaling.
    auto x0=dn(f-2e-12),x1=up(f+2e-12);
    return{std::max(0.,dn(std::ldexp(x0,j))),up(std::ldexp(x1,j))};
}
I expi(I x){return{exp_point(x.l).l,exp_point(x.h).h};}
I sqi(I a){
    if(a.l>=0||a.h<=0)return a*a;
    double x=std::max(std::abs(a.l),std::abs(a.h));return{0,up(x*x)};
}
I abs_i(I a){if(a.l>=0)return a;if(a.h<=0)return -a;return{0,std::max(-a.l,a.h)};}

const I pi(dn(3.141592653589793),up(3.141592653589793));
const I density=I(2)/isqrt(I(3)), C=pi*density, lambda=I(4)*sqi(pi)/I(3);
const I log3(dn(1.0986122886681098),up(1.0986122886681098));
constexpr int M=2048, N=4*M, R=8;
const I h=I(1)/I(M), one(1);
const I TAIL(dn(-1e-13),up(1e-13));
array<int,R*R+1> mult;

I negex(I p){
    assert(p.l>=0);
    if(p.l>745)return{0,std::numeric_limits<double>::denorm_min()};
    if(p.h>745)return{0,exp_point(-p.l).h};
    return expi(-p);
}
double absup(I a){return std::max(std::abs(a.l),std::abs(a.h));}
struct Kernel {
    I factor;
    array<I,N+1> x{},v{};
    array<array<I,3>,N+1> phi{};
    array<I,3> quad{};
    Kernel(I a):factor(a){
        for(int k=0;k<=N;++k){
            x[k]=I(double(k)/M);
            v[k]=factor*expi(x[k]);I Z=0;
            for(int Q=1;Q<=R*R;++Q)if(mult[Q])Z=Z+I(mult[Q])*negex(I(Q)*v[k]);
            for(int n=0;n<=2;++n)phi[k][n]=Z*I((k%2)?4:((k==0||k==N)?1:2))*h/I(3)*ipow(x[k],n);
        }
        // Simpson panels [x[k],x[k+2]], y in [-3,4] for exp(y*x).
        I hs=ipow(I(2)*h,5)/I(2880);
        for(int k=0;k<N;k+=2){
            I b=x[k+2];array<I,3> d{};
            I ey=expi(I(4)*b);
            for(int Q=1;Q<=R*R;++Q)if(mult[Q]){
                I t=I(Q)*v[k+2],a=t+I(4);
                I r2=sqi(a)+t;
                I r3=ipow(a,3)+I(3)*t*a+t;
                I r4=ipow(a,4)+I(6)*t*sqi(a)+I(4)*t*a+I(3)*sqi(t)+t;
                I v=I(mult[Q])*ey*negex(I(Q)*this->v[k]);
                d[0]=d[0]+v*r4;
                d[1]=d[1]+v*(b*r4+I(4)*r3);
                d[2]=d[2]+v*(sqi(b)*r4+I(8)*b*r3+I(12)*r2);
            }
            for(int n=0;n<=2;++n)quad[n]=quad[n]+hs*d[n];
        }
    }
    array<I,3> calc(double y)const {
        assert(y>=-3 && y<=4);
        array<I,3> p{};
        for(int k=0;k<=N;++k){
            I e=expi(I(y)*x[k]);
            for(int n=0;n<=2;++n)p[n]=p[n]+e*phi[k][n];
        }
        for(int n=0;n<=2;++n)p[n]=p[n]+I(-quad[n].h,quad[n].h)+TAIL;
        return p;
    }
};

struct State {
    Kernel dir,rec;
    std::map<double,array<I,3>> d,r;
    State():dir(I(1)),rec(lambda){}
    const array<I,3>& at(double u,bool a){
        auto& m=a?d:r;auto it=m.find(u);
        if(it==m.end())it=m.emplace(u,a?dir.calc(u):rec.calc(1-u)).first;
        return it->second;
    }
    array<I,3> A(I u){
        auto dl=at(u.l,true),dh=at(u.h,true);
        auto rl=at(u.l,false),rh=at(u.h,false);
        array<I,3>D;
        for(int n=0;n<=2;++n){
            I b=I(rh[n].l,rl[n].h)*(n==1?-I(1):I(1));
            D[n]=I(dl[n].l,dh[n].h)+C*b;
        }
        D[0]=D[0]-one/u;
        D[1]=D[1]+one/sqi(u);
        D[2]=D[2]-I(2)/ipow(u,3);
        I b=u-one;
        return {C+b*D[0],D[0]+b*D[1],I(2)*D[1]+b*D[2]};
    }
    I shifted(I u){auto z=u+one;z.h=std::min(z.h,4.);return z;}
    I h1(I u){
        assert(u.l>1);
        auto a=A(u),b=A(shifted(u));
        I g=expi(-log3*(u+one));
        return I(6)/(I(6)*u+I(2))+I(2)/u-one/(u-one)-log3*g/(one-g)+a[1]/a[0]-b[1]/b[0];
    }
    I h2(I u){
        auto a=A(u),b=A(shifted(u));
        I g=expi(-log3*(u+one));
        I pole=one/sqi(I(u.h)-one);
        return -I(36)/sqi(I(6)*u+I(2))-I(2)/sqi(u)+pole+sqi(log3)*g/sqi(one-g)
               +a[2]/a[0]-sqi(a[1]/a[0])-b[2]/b[0]+sqi(b[1]/b[0]);
    }
    I H(I u){
        auto a=A(u),b=A(shifted(u));I g=expi(-log3*(u+one));
        return (I(6)*u+I(2))*sqi(u)*a[0] / ((u-one)*(one-g)*b[0]);
    }
};
int main(){
    assert(std::fegetround()==FE_TONEAREST);
    for(int a=-R;a<=R;++a)for(int b=-R;b<=R;++b)if((a||b)&&std::abs(a+b)<=R)mult[a*a+a*b+b*b]++;
    State s;
    printf("Simpson residual upper direct %.13g %.13g %.13g reciprocal %.13g %.13g %.13g\n",
           s.dir.quad[0].h,s.dir.quad[1].h,s.dir.quad[2].h,s.rec.quad[0].h,s.rec.quad[1].h,s.rec.quad[2].h);
    double H2=INFINITY,H1=INFINITY;
    constexpr int K=128;
    for(int i=K;i<9*K/4;++i){I u(double(i)/K,double(i+1)/K);
        auto b=s.h2(u);assert(b.l>0);H2=std::min(H2,b.l);}
    for(int i=9*K/4;i<3*K;++i){I u(double(i)/K,double(i+1)/K);
        auto b=s.h1(u);assert(b.l>0);H1=std::min(H1,b.l);}
    printf("log H second derivative lower %.13g on (1,2.25]; first derivative lower %.13g on [2.25,3]\n",H2,H1);
    double l=1.5,h=2.25;
    for(int i=0;i<50;++i){
        double x=(l+h)/2;
        auto b=s.h1(I(x));
        if(b.l>0)h=x;else if(b.h<0)l=x;else{
            double lo=x-2e-9,hi=x+2e-9;
            if(s.h1(I(lo)).h<0 && s.h1(I(hi)).l>0){l=lo;h=hi;}
            break;
        }
    }
    auto lo=s.h1(I(l)),hi=s.h1(I(h));
    assert(lo.h<0 && hi.l>0);auto H=s.H(I(l,h));
    printf("p* in [%.13g,%.13g] H* in [%.13g,%.13g]\n",2*l,2*h,H.l,H.h);
}
