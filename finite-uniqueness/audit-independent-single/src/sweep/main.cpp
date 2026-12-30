// The curvature stages do not read the output of the localization stages.
#include "rectangle.hpp"
#include <string>
using namespace sweep;
int main(int argc,char**argv){
 envcheck();
 need(argc==2,"specify small_location, large_location, small_curve or large_curve");
 std::string mode=argv[1];
 if(mode=="small_location"){
    Search s(20,56);
    s.tol=.007;
    s.run();
    test(s.school,true);
    puts("PASS small_location enclosure in stated tube, 0<p<=1/20");
 }else if(mode=="large_location"){
    Wide w({(I(1)/20).l,(I(1)/7).h});
    w.tol=.0045;
    w.n=29;
    w.run();
    test(w.pool);
    puts("PASS large_location enclosure in stated tube, 1/20<=p<=1/7");
 }else if(mode=="small_curve"){
    Pool c=small_box();
    Atlas s(c);
    s.margin=1;
    need(s.run(20),"small p curvature");
    puts("PASS small_curve margin=1");
 }else if(mode=="large_curve"){
    Tube c=large_box();
    PathCover s(c);
    s.margin=1;
    need(s.run(),"large p curvature");
    puts("PASS large_curve margin=1");
 }else fail("unknown mode");
}
