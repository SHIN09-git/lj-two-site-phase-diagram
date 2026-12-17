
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

const I pi(dn(3.141592653589793),up(3.141592653589793));
const I density=I(2)/isqrt(I(3)), C=pi*density, lambda=I(4)*sqi(pi)/I(3);
const I log3(dn(1.0986122886681098),up(1.0986122886681098));
constexpr int M=4096, N=4*M, R=8;
const I h=I(1)/I(M), one(1);
const I TAIL(dn(-5e-11),up(5e-11));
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
        // Simpson panels [x[k],x[k+2]], y in [-6,7] for exp(y*x).
        I hs=ipow(I(2)*h,5)/I(2880);
        for(int k=0;k<N;k+=2){
            I b=x[k+2];array<I,3> d{};
            I ey=expi(I(7)*b);
            for(int Q=1;Q<=R*R;++Q)if(mult[Q]){
                I t=I(Q)*v[k+2],a=t+I(7);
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
        assert(y>=-6 && y<=7);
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
    I shifted(I u,int n=1){auto z=u+I(n);z.h=std::min(z.h,7.);return z;}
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

I J(State& s,I x){
    I u=x/I(2),v=u+one,w=u+I(2),g1=expi(-log3*v),g2=expi(-log3*w);
    return I(2)*u/v*(one-g2)/(one-g1)*s.A(w)[0]/s.A(v)[0];
}
I go(State& s,I p,I q){
    I A=s.H(p/I(2)),B=s.H(q/I(2)),a=J(s,p),b=J(s,q);
    return (A-B)*(a-b)/sqi(p-q)-rat(4,3);
}
I K(State& s,I p,I q){
    I Hp=s.H(p/I(2)),Hq=s.H(q/I(2)),Jp=J(s,p),Jq=J(s,q);
    I Aa=p*(p-q)/I(12), B=p*(Jp-Jq)/I(48);
    I Ba=p*(-(p+I(4))*Jp+(q+I(4))*Jq)/I(48);
    I C=-p*(Jp*J(s,p+I(2))-Jq*J(s,q+I(2)))/I(288);
    I La=p*(-(p+I(2))*Hp+(q+I(2))*Hq)/I(16);
    return Aa*(one-I(7)*(p+q+I(5)))/I(8)-B/Aa*La-I(3)*Aa*Ba/(I(4)*B)+rat(11,24)*C*sqi(Aa/B);
}
I powq(int Q,I u){
    // Only log(2) and log(3) are needed for normalization; use
    // a direct atanh series with power-of-two argument reduction.
    int j=0,a=Q;while(a>=2){a/=2;++j;}
    auto log1=[](I x){I v=(x-one)/(x+one), vv=sqi(v), term=v, sum=0;
        for(int k=0;k<32;++k){sum=sum+term/I(2*k+1);term=term*vv;}
        return I(2)*sum+I(-1e-28,1e-28);};
    I L=I(j)*log1(I(2))+log1(I(Q)/I(1<<j));
    return expi(-L*u);
}
std::map<int,long long> cnt;
I Zsum(I s,bool e){
    assert(s.l>=2);
    I Z=0;
    for(auto [Q,M]:cnt)if(e?Q%3!=0:true)Z=Z+I(M)*powq(Q,s);
    // x >= 2 and Q >= 3j^2/4; discard exponents above 2 in tail.
    return Z+I(0,(I(16)/I(3)/sqi(I(180))).h);
}

I trig_det(I u){return expi(log3*(I(2)-u))-one;}
I apmom(I v){
    I x=0;
    for(auto [Q,m]:cnt)x=x+I(m)*powq(Q,v)/I(8);
    // signed sum weight (2m+n)^3.  Multiplication by 1/8 above
    // gives v_x^3. For omitted j, |v_x|^3<=Q^(3/2).
    I t=I(16)/I(3)/sqi(I(180));return x+I(-t.h,t.h);
}
int main(){
    assert(std::fegetround()==FE_TONEAREST);
    for(int a=-R;a<=R;++a)for(int b=-R;b<=R;++b)if((a||b)&&std::abs(a+b)<=R)mult[a*a+a*b+b*b]++;
    State S;I q=I(3),l=rat(74186316,10000000),h=rat(74186330,10000000);
    assert(go(S,l,q).h<0 && go(S,h,q).l>0);
    I p(l.l,h.h),r=(p+I(2))/I(2),s=(q+I(2))/I(2);
    I kk=K(S,p,q);
    assert(kk.l>0);
    I Hp=S.H(p/I(2)),Hq=S.H(q/I(2)),Jp=J(S,p),Jq=J(S,q);
    I Aa=p*(p-q)/I(12), B=p*(Jp-Jq)/I(48);
    I C=-p*(Jp*J(S,p+I(2))-Jq*J(S,q+I(2)))/I(288);
    I D=p*(Hq/(I(3)*q+I(2))*trig_det(s)-Hp/(I(3)*p+I(2))*trig_det(r))/I(8);
    I alpha=sqi(Aa)/(I(4)*B);
    for(int a=-180;a<=180;++a)for(int b=-180;b<=180;++b)if((a||b)&&std::abs(a+b)<=180)cnt[a*a+a*b+b*b]++;
    I Ep=Zsum(r,true),Eq=Zsum(s,true);
    cnt.clear();
    for(int a=-180;a<=180;++a)for(int b=-180;b<=180;++b)
      if((a||b)&&std::abs(a+b)<=180){
        int l=((a-b)%3+3)%3,g=(l==1)?1:(l==2)?-1:0; long long v=2*a+b;
        cnt[a*a+a*b+b*b]+=g*v*v*v;
      }
    I AP=p/(I(2)*isqrt(I(2)))*((p+I(2))*apmom(r+one)/Ep-(q+I(2))*apmom(s+one)/Eq);
    I cubic=p*I(2)*pi*density/(I(3)*Eq), loss=sqi(AP)/(I(2)*isqrt(-I(324)*C*D));
    printf("q=3 spectral margin K/E_r=[%g,%g], acoustic cubic/E_r=[%g,%g], maximal angular debit/E_r=[%g,%g]\n",kk.l,kk.h,cubic.l,cubic.h,loss.l,loss.h);
    assert(kk.l>0 && D.l>0 && C.h<0 && cubic.l>loss.h);
    I x=16;
    I Fright=I(6)*kk+alpha*D*sqi(x)/(I(216)*B)-sqi(AP)*sqi(x)/(-I(324)*C+D*sqi(x));
    printf("q->3+, missing-cubic intermediate scale x=16 limit/E_r=[%g,%g]\n",Fright.l,Fright.h);
    assert(Fright.h<0);

    I aa=I(6)*kk, bb=alpha*D/(I(216)*B), cc=sqi(AP), mm=-I(324)*C;
    assert((aa*sqi(D)-I(2)*bb*mm*D-cc*D).h<0);
    auto deriv=[&](I x){I y=sqi(x);return (cc*(mm-D*y))/sqi(mm+D*y)+aa/y-bb;};
    auto Sx=[&](I x){return cc*x/(mm+D*sqi(x))-aa/x-bb*x;};
    I lo=rat(392,10),hi=rat(396,10);
    assert(deriv(lo).l>0 && deriv(hi).h<0);
    double sup=0;
    for(int n=0;n<64;n++){
        I a=rat(392*64+4*n,10*64),b=rat(392*64+4*(n+1),10*64);
        sup=std::max(sup,Sx(I(a.l,b.h)).h);
    }
    double inf=Sx(rat(1968,50)).l;
    assert(inf>0 && sup<cubic.l);
    I arg=cubic/I(inf,sup);
    assert(arg.l>8 && arg.h<16);
    auto logtiny=[](I v){
        I t=(v-one)/(v+one),term=t,s=0,w=sqi(t);
        for(int j=0;j<32;j++){s=s+term/I(2*j+1);term=term*w;}
        return I(2)*s+I(-1e-28,1e-28);
    };
    I eta=(I(3)*logtiny(I(2))+logtiny(arg/I(8)))/I(2);
    printf("q=3 double scale threshold eta in [%g,%g], max debit/E_r [%g,%g], peak x in [39.2,39.6]\n",eta.l,eta.h,inf,sup);
    assert(eta.l>1.20 && eta.h<1.23);
}
