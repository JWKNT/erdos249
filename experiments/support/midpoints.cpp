#include "midpoint_search.hpp"

int main(int argc,char** argv) {
    int X=argc>1?std::stoi(argv[1]):8192;
    if(X<4||X>131072) return 2;
    std::vector<int> a(3*X+3);
    std::iota(a.begin(),a.end(),0);
    for(int p=2;p<=3*X+2;++p) if(a[p]==p)
        for(int n=p;n<=3*X+2;n+=p) a[n]-=a[n]/p;
    std::vector<U> label(a.size());
    for(int n=3;n<=3*X+2;++n) {
        a[n]/=2;
        label[n]=2*label[n-1]+a[n];
    }
    std::cout<<"K\td\todd\tmissing2\tmissing3\tprefix\tshared\n";
    bool prime_only=argc>2 && std::string(argv[2])=="prime";
    for(int k=4;k<=X;++k) Test(k,a,label,prime_only).run();
}
