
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
constexpr int M=512, N=4*M, R=8;
const I h=I(1)/I(M), one(1);
const I TAIL(dn(-2e-12),up(2e-12));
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
            I ey=expi(I(5)*b);
            for(int Q=1;Q<=R*R;++Q)if(mult[Q]){
                I t=I(Q)*v[k+2],a=t+I(5);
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
        assert(y>=-4 && y<=5);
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
    I shifted(I u,int n=1){auto z=u+I(n);z.h=std::min(z.h,5.);return z;}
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
    I Hfloor(I u){
        auto a=A(u),b=A(shifted(u));I g=expi(-log3*(u+one));
        I den=(u-one)*(one-g)*b[0];
        return (I(6)*u+I(2))*sqi(u)*a[0]/I(den.h);
    }
    array<I,2> Jder(I u){
        auto a=A(shifted(u,1)),b=A(shifted(u,2));
        I v=u+one,g1=expi(-log3*v),g2=expi(-log3*(u+I(2)));
        I L1=a[1]/a[0],L2=b[1]/b[0], J=I(2)*u/v*(one-g2)/(one-g1)*b[0]/a[0];
        I d=one/u-one/v+log3*(g2/(one-g2)-g1/(one-g1))+L2-L1;
        I e=-one/sqi(u)+one/sqi(v)-sqi(log3)*(g2/sqi(one-g2)-g1/sqi(one-g1))
            +b[2]/b[0]-sqi(L2)-a[2]/a[0]+sqi(L1);
        return {J*d/I(2),J*(sqi(d)+e)/I(4)};
    }
};
int main(){
    assert(std::fegetround()==FE_TONEAREST);
    for(int a=-R;a<=R;++a)for(int b=-R;b<=R;++b)if((a||b)&&std::abs(a+b)<=R)mult[a*a+a*b+b*b]++;
    State s;constexpr int K=512;
    double jl=INFINITY,ju=-INFINITY,j2l=INFINITY,h2l=INFINITY,h1l=INFINITY,h1u=-INFINITY;
    for(int i=K;i<3*K;++i){
        I u(double(i)/K,double(i+1)/K);
        auto j=s.Jder(u);
        jl=std::min(jl,j[0].l);ju=std::max(ju,j[0].h);
        if(i<5*K/2){
            j2l=std::min(j2l,j[1].l);
            I extra=u.l>1?sqi(s.h1(u)):I(0);
            h2l=std::min(h2l,(s.Hfloor(u)*(s.h2(u)+extra)/I(4)).l);
        }
        if(i>=5*K/2)h1l=std::min(h1l,(s.H(u)*s.h1(u)/I(2)).l);
        if(i>=K*7/4 && i<5*K/2)h1u=std::max(h1u,(s.H(u)*s.h1(u)/I(2)).h);
    }
    printf("J' [%g,%g], J'' >= %g, H'' >= %g, H' [5,6] >= %g, H' [3.5,5] <= %g\n",jl,ju,j2l,h2l,h1l,h1u);
    assert(jl>.970 && ju<4./3 && j2l>-.263 && h2l>.558 && h1l>1.82 && h1u<1.996);
    double lo=2.1,hi=2.25;
    auto fun=[&](double x){I u(x);return s.H(u)*s.h1(u)/I(2)*s.Jder(u)[0]-rat(4,3);}; assert(fun(lo).h<0 && fun(hi).l>0);
    for(int k=0;k<26;++k){
        double x=(lo+hi)/2;I u(x);I d=s.H(u)*s.h1(u)/I(2)*s.Jder(u)[0]-rat(4,3);
        if(d.h<0)lo=x;else if(d.l>0)hi=x;else break;
    }
    assert(2*lo>4.36838 && 2*hi<4.36843);
    printf("nonlinear diagonal root [%.12g,%.12g]\n",2*lo,2*hi);
}
