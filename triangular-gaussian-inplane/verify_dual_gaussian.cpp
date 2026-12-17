// Reciprocal positive-semidefinite comparison for the in-plane Gaussian heat symbol.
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

constexpr int R=3;
const I SQ3=isqrt(I(3));
const I ERR(dn(-1e-21),up(1e-21));
const I FIELDERR(dn(-1e-7),up(1e-7));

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
I analytic_point(double x,int kind){
    // kind 0,1: (1-e^-x)/x, (e^-x-1+x)/x^2, decreasing on x>=0.
    // kind 2..5: (cosh x-1)/x^2, (cosh x-1-x^2/2)/x^4, sinh x/x,
    // (sinh x-x)/x^3, increasing on x>=0.
    if(kind<2){
        if(x<=.5){
            int shift=kind+1;
            I a=kind==0?I(1):I(.5),b=a;
            for(int j=1;j<=18;j++){a=a*I(-x)/I(j+shift);b=b+a;}
            return b+I(dn(-1e-20),up(1e-20));
        }
        I t=I(x),e=exp_point(-x);
        return kind==0?(I(1)-e)/t:(e-I(1)+t)/sqi(t);
    }
    if(x<=1.5){
        static const int shift[]={2,4,1,3};
        int s=shift[kind-2];
        I a=1;
        for(int j=2;j<=s;j++)a=a/I(j);
        I b=a,X=I(x)*I(x);
        for(int j=1;j<=12;j++){a=a*X/I((2*j+s-1)*(2*j+s));b=b+a;}
        return b+I(dn(-1e-21),up(1e-21));
    }
    I t=I(x),a=exp_point(x),b=exp_point(-x),C=(a+b)/I(2),S=(a-b)/I(2);
    if(kind==2)return(C-I(1))/sqi(t);
    if(kind==3)return(C-I(1)-sqi(t)/I(2))/ipow(t,4);
    if(kind==4)return S/t;
    return (S-t)/ipow(t,3);
}
I analytic_i(I x,int k){
    assert(x.l>=-1e-14);
    I a=analytic_point(std::max(0.,x.l),k),b=analytic_point(x.h,k);
    return k<2 ? I(b.l,a.h) : I(a.l,b.h);
}

struct G {int a,b,s;};
std::vector<G> gs,normgs;
std::map<double,array<I,2>> mounts;
array<I,2> normalizer(double z){
    auto it=mounts.find(z);if(it!=mounts.end())return it->second;
    I L=1,M=0;
    for(auto G:normgs){
        I a=I(G.s)*I(z),w=I(2)*expi(-a);
        L=L+w*(I(1)-rat(5,2)*a+rat(3,4)*sqi(a));
        M=M+w*I(G.s)*(rat(7,2)-I(4)*a+rat(3,4)*sqi(a));
    }
    array<I,2> o={L+ERR,M+ERR};return mounts[z]=o;
}
struct Zbox {
    I z,c,ez,B;
    std::vector<I> e;
    Zbox(I Z):z(Z),ez(expi(-I(3)*Z)){
        auto a=normalizer(Z.l),b=normalizer(Z.h);
        // Both L_z and -L'_z decrease for z>=2 by termwise differentiation.
        c=I(b[1].l,a[1].h)/I(b[0].l,a[0].h);
        assert(c.l>0 && c.h<I(1).l);
        B=0;
        for(auto G:gs){e.push_back(I(2)*expi(-I(G.s-3)*Z));
            B=B+e.back()*(I(G.s)-c)*I(G.s)/I(2);}
        B=B+FIELDERR;
    }
};
array<I,3> matrix(const Zbox& z,I r,I s){
    I V=isqrt(I(3)+sqi(s)),kr=r*V/I(2),U=sqi(kr),g0=z.z*U;
    I EE=expi(-g0);
    I E1=-z.z*analytic_i(g0,0),E2=sqi(z.z)*analytic_i(g0,1);
    I X=EE-z.c*E1;
    I T=0,C=0;
    for(size_t i=0;i<gs.size();i++){
        auto g=gs[i];
        I A=I(g.a)+I(g.b)/I(2),B=I(3*g.b)/I(2);
        I x=(I(3)*A+B*s)/V,y=SQ3*(-A*s+B)/V;
        I x2=sqi(x),y2=sqi(y),xy=x*y,p=I(g.s)-z.c,om=I(2)*z.z*x;
        I w=abs_i(om)*kr,w2=sqi(om);
        I c1=w2*analytic_i(w,2),c2=sqi(w2)*analytic_i(w,3);
        I s0=om*analytic_i(w,4),s1=w2*om*analytic_i(w,5);
        I D1=E1+EE*c1,D2=E2+c2+E1*c1,Ecos=EE*(I(1)+U*c1);
        I S2=s1+E1*s0,Es=EE*s0;
        I fL=p*x2*D2+(p+I(5)*x2)*D1+Ecos
             -I(2)*x*(p+x2)*S2-I(4)*x*Es;
        I fT=p*y2*D1+y2*Ecos-I(2)*x*y2*Es;
        I fC=p*xy*D2+I(3)*xy*D1-y*(p+I(2)*x2)*S2-y*Es;
        X=X+z.e[i]*z.ez*fL;
        T=T+z.e[i]*fT;
        C=C+z.e[i]*fC;
    }
    return{X+z.ez*FIELDERR,T+FIELDERR,C+FIELDERR};
}
array<I,3> direct(const Zbox& z,I r,I s){
    I V=isqrt(I(3)+sqi(s)),kr=r*V/I(2),U=sqi(kr);
    I X=(U-z.c)*U*expi(-z.z*U)/z.ez-z.B,T=-z.B,C=0;
    for(auto g:gs){
        I A=I(g.a)+I(g.b)/I(2),B=I(3*g.b)/I(2);
        I x=(I(3)*A+B*s)/V,y=SQ3*(-A*s+B)/V;
        for(int j:{-1,1}){
            I u=kr+I(j)*x,v=I(j)*y,S=I(g.s)+U+I(2*j)*kr*x;
            I c=(S-z.c)*expi(-z.z*(S-I(3)));
            X=X+c*sqi(u);T=T+c*sqi(v);C=C+c*u*v;
        }
    }
    return{X+FIELDERR,T+FIELDERR,C+FIELDERR};
}
std::map<std::pair<double,double>,Zbox> cache;
const Zbox& box(I z){
    auto key=std::make_pair(z.l,z.h);
    auto it=cache.find(key);
    if(it==cache.end())it=cache.emplace(key,Zbox(z)).first;
    return it->second;
}
bool positive_subset(const Zbox& z,I r,I s,double& margin){
    I x=SQ3*r/I(2),y=r*s/I(2),k2=sqi(r)*(I(3)+sqi(s))/I(4);
    if(k2.l<= z.c.h)return false; // zero is a closest reciprocal point in the cell
    array<I,3> vx={x,x-SQ3,x-SQ3/I(2)},vy={y,y,y-rat(3,2)};
    array<I,3> w;
    I trace=0;
    for(int j=0;j<3;j++){
        I a=sqi(vx[j])+sqi(vy[j]);
        w[j]=(a-z.c)*expi(-z.z*(a-I(3)));
        if(w[j].l<=0)return false;
        trace=trace+w[j]*a;
    }
    I cross01=y*SQ3,cross02=y*SQ3/I(2)-rat(3,2)*x,
        cross12=rat(3,2)*(SQ3-x)-y*SQ3/I(2);
    I det=w[0]*w[1]*sqi(cross01)+w[0]*w[2]*sqi(cross02)+w[1]*w[2]*sqi(cross12);
    I slack=det/(z.B*trace)-I(1);
    if(slack.l<=0)return false;
    margin=slack.l;return true;
}
struct Info{long b=0,ok=0;int d=0;double minrel=1,minL=INFINITY,minT=INFINITY;};
void prove(const Zbox& z,I r,I s,int d,Info& w){
    ++w.b;w.d=std::max(d,w.d);
    bool far=r.l>=.25;
    double slack;
    if(far && positive_subset(z,r,s,slack)){++w.ok;w.minrel=std::min(w.minrel,slack);return;}
    auto V=far?direct(z,r,s):matrix(z,r,s);
    I rel=0;
    if(V[0].l>0 && V[1].l>0){
        I kr2=sqi(r)*(I(3)+sqi(s))/I(4);
        rel=I(1)-(far?I(1):kr2*z.ez)*sqi(V[2])/(V[0]*V[1]);
        if(rel.l>0){
            w.ok++;w.minrel=std::min(w.minrel,rel.l);
            w.minL=std::min(w.minL,V[0].l);w.minT=std::min(w.minT,V[1].l);
            return;
        }
    }
    if(d>=40){std::fprintf(stderr,"failed z=[%.12g,%.12g] r=[%.12g,%.12g] s=[%.12g,%.12g] %.12g %.12g %.12g\n",z.z.l,z.z.h,r.l,r.h,s.l,s.h,V[0].l,V[1].l,rel.l);std::abort();}
    double a=(z.z.h-z.z.l)/3,b=r.h-r.l,c=s.h-s.l;
    if(a>=b && a>=c){double m=(z.z.l+z.z.h)/2;prove(box(I(z.z.l,m)),r,s,d+1,w);prove(box(I(m,z.z.h)),r,s,d+1,w);}
    else if(b>=c){double m=(r.l+r.h)/2;prove(z,I(r.l,m),s,d+1,w);prove(z,I(m,r.h),s,d+1,w);}
    else {double m=(s.l+s.h)/2;prove(z,r,I(s.l,m),d+1,w);prove(z,r,I(m,s.h),d+1,w);}
}
int main(){
    assert(std::fegetround()==FE_TONEAREST);
    for(int a=0;a<=R+1;a++)for(int b=-R-1;b<=R+1;b++){
        int j=std::max({a,std::abs(b),std::abs(a+b)});
        if((!a&&b<=0)||j>R+1)continue;
        auto g=G{a,b,3*(a*a+a*b+b*b)};
        normgs.push_back(g);
        if(j<=R)gs.push_back(g);
    }
    assert(normgs.size()==3*(R+1)*(R+2)/2);
    assert(gs.size()==3*R*(R+1)/2);
    for(int j=2;j<16;j++){
        Info w;prove(box(I(j,j+1)),I(0,.25),I(0,1),0,w);prove(box(I(j,j+1)),I(.25,1),I(0,1),0,w);
        printf("dual z in [%d,%d] certified %ld boxes, depth %d, positivity L %.12g T %.12g det relative %.12g\n",
               j,j+1,w.ok,w.d,w.minL,w.minT,w.minrel);std::fflush(stdout);
    }
}
