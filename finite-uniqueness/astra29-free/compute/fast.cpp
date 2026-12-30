#include "newton.hpp"
int main(int argc,char**argv){
 using namespace lift;
 auto start=chrono::steady_clock::now();
 bool noisy=getenv("VERBOSE");
 for(int i=1;i<argc;i++){
    int m=atoi(argv[i]);
    cert::require(m>=7 && m<=1000000,"m out of range");
    Step step(m);step.verbose=noisy;
    auto ans=step.solve(getenv("STAGES")?atoi(getenv("STAGES")):2);
    printf("%d",m);
    for(auto t:ans)printf(" %a,%a",t.v,t.l);
    puts("");fflush(stdout);
 }
 if(noisy)cerr<<chrono::duration<double>(chrono::steady_clock::now()-start).count()<<" seconds\n";
}
