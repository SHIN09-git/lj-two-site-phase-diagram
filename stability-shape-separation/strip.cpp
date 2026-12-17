// Outward-rounded interval proof of a forbidden band in planar LJ shape space.
#include <algorithm>
#include <array>
#include <cassert>
#include <cfenv>
#include <cmath>
#include <iomanip>
#include <iostream>
#include <limits>
#include <stdexcept>
#include <vector>
using std::nextafter;
const double INF=std::numeric_limits<double>::infinity();
static_assert(std::numeric_limits<double>::is_iec559);
struct B { double l, u; };
B pt(double a){return {a,a};}
double dn(double a){return nextafter(a,-INF);}
double up(double a){return nextafter(a, INF);}
B operator+(B a,B b){return {dn(a.l+b.l),up(a.u+b.u)};}
B operator-(B a,B b){return {dn(a.l-b.u),up(a.u-b.l)};}
B operator*(B a,B b){
    std::array<double,4> c={a.l*b.l,a.l*b.u,a.u*b.l,a.u*b.u};
    auto [z,w]=std::minmax_element(c.begin(),c.end());return {dn(*z),up(*w)};
}
B inv(B a){if(a.l<=0)throw std::runtime_error("nonpositive divisor");return {dn(1/a.u),up(1/a.l)};}
B operator/(B a,B b){return a*inv(b);}
B sq(B a){
    double hi=up(std::max(a.l*a.l,a.u*a.u));
    if(a.l<=0 && a.u>=0)return {0,hi};
    return {dn(std::min(a.l*a.l,a.u*a.u)),hi};
}
B powp(B a,int n){B u=pt(1);for(int k=0;k<n;++k)u=u*a;return u;}
B fr(int a,int b){return pt(a)/pt(b);}
const int R=12;
const B Tail3=pt(8)*powp(fr(10,7),3)/pt(4*R*R*R*R);
const B Tail6=pt(8)*powp(fr(10,7),6)/(pt(10)*powp(pt(R),10));
struct Box{B t,h;int depth;};
struct Test{double lo,hi;std::array<int,4> pol;};

double prove(Box box,const std::array<int,4>& a){
    auto [r,s,u,v]=a;
    B H=box.h, T=box.t;
    B ne=pt(r*r)+pt(s*s)/H, np=pt(u*u)+pt(v*v)/H, norm=ne*np;
    B err=(pt(13)*Tail6+pt(14)*Tail3)*norm/pt(2);
    B A=pt(0), C=pt(0);
    for(int m=0;m<=R;++m)for(int n=-R;n<=R;++n){
        if(m==0 && n<=0)continue;
        B x=pt(m)+T*pt(n), P=sq(pt(u)*x+pt(v*n));
        B Q=sq(x)+H*pt(n*n), E=sq(pt(r)*x+pt(s*n));
        B iQ=inv(Q), z=P*iQ, v4=powp(iQ,4), v7=v4*powp(iQ,3);
        B rep=E*v7*(pt(14)*z-np), attr=E*v4*(pt(8)*z-np);
        A=A+rep;
        C=C+(rep-pt(2)*attr);
    }
    B cap=(B{std::max(A.l,C.l),std::max(A.u,C.u)}+err)/norm;
    return cap.u;
}
int main(){
    if(std::fegetround()!=FE_TONEAREST || !std::numeric_limits<double>::is_iec559)
        throw std::runtime_error("IEEE 754 round-to-nearest required");
    const B T={fr(11,50).l,fr(7,25).u};
    std::array<B,5> H={fr(23,25),fr(11,10),fr(7,5),pt(2),fr(81,25)};
    std::array<std::array<int,4>,4> modes={
        std::array<int,4>{0,1,3,-1},{2,-1,0,1},{1,-1,0,1},{1,-3,0,1}};
    for(int j=0;j<4;++j){
        std::vector<Box> stack{{T,{H[j].l,H[j+1].u},0}};
        int cells=0,depth=0;
        double cap=-INF;
        while(!stack.empty()){
            Box b=stack.back();stack.pop_back();
            double z=prove(b,modes[j]);
            if(z < -.01){
                ++cells;depth=std::max(depth,b.depth);cap=std::max(cap,z);continue;
            }
            if(b.depth>=28)throw std::runtime_error("failed to certify a box");
            Box c=b;++b.depth;++c.depth;
            if(b.t.u-b.t.l >= .5*(b.h.u-b.h.l)){
                double m=b.t.l+(b.t.u-b.t.l)*.5;b.t.u=m;c.t.l=m;
            }else{
                double m=b.h.l+(b.h.u-b.h.l)*.5;b.h.u=m;c.h.l=m;
            }
            stack.push_back(c);stack.push_back(b);
        }
        std::cout<<j+1<<" leaves "<<cells<<" depth "<<depth<<" max outward Rayleigh "
                 <<std::setprecision(16)<<cap<<"\n";
    }
}
