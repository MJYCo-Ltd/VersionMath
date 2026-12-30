#include <Math/SimplePolygon.h>
#include <algorithm>
#include <cmath>
#include <iostream>
#include <limits>
#include <vector>

int CheckSimplePolygon()
{
    int failures = 0;
    const auto check = [&](bool ok, const char* name)
    {
        if(!ok) { std::cerr << "SimplePolygon: " << name << '\n'; ++failures; }
    };
    using Point = Math::SimplePolygonPoint;
    const auto validateL = [&](std::vector<Point> ring, int axis)
    {
        Math::SimplePolygonMesh mesh;
        if(!Math::TriangulateSimplePolygon(ring,mesh)) { check(false,"valid L ring rejected"); return; }
        check(mesh.indices.size()==12,"concave L triangle count");
        double area=0, winding=0;
        bool filled=false;
        const auto orient = [axis](const Point& a,const Point& b,const Point& c)
        {
            const double ax=axis==0 ? a.x:a.y, ay=axis==0 ? a.y:a.z;
            const double bx=axis==0 ? b.x:b.y, by=axis==0 ? b.y:b.z;
            const double cx=axis==0 ? c.x:c.y, cy=axis==0 ? c.y:c.z;
            return (bx-ax)*(cy-ay)-(by-ay)*(cx-ax);
        };
        for(std::size_t i=0;i<mesh.indices.size();i+=3)
        {
            const auto aIndex=mesh.indices[i], bIndex=mesh.indices[i+1], cIndex=mesh.indices[i+2];
            if(aIndex>=mesh.vertices.size() || bIndex>=mesh.vertices.size() || cIndex>=mesh.vertices.size())
            { check(false,"triangle vertex index"); continue; }
            const auto& a=mesh.vertices[aIndex];
            const auto& b=mesh.vertices[bIndex];
            const auto& c=mesh.vertices[cIndex];
            const double signedArea=orient(a,b,c);
            if(i==0) winding=signedArea>0 ? 1 : -1;
            check(signedArea*winding>0,"triangle winding");
            area+=std::abs(signedArea)*.5;
            for(double x : {1.5,2.5}) for(double y : {1.5,2.5})
            {
                const Point p=axis==0 ? Point(x,y,0) : Point(7,x,y);
                if(orient(a,b,p)*winding>=0 && orient(b,c,p)*winding>=0 && orient(c,a,p)*winding>=0) filled=true;
            }
        }
        check(std::abs(area-5)<1e-10,"actual triangle area");
        check(!filled,"concave notch is empty");
    };
    for(int axis : {0,1})
    {
        const auto at=[axis](double x,double y) { return axis==0 ? Point(x,y,0) : Point(7,x,y); };
        std::vector<Point> ring{at(0,0),at(3,0),at(3,1),at(1,1),at(1,3),at(0,3)};
        validateL(ring,axis);
        std::reverse(ring.begin(),ring.end());
        validateL(ring,axis);
        ring.push_back(ring.front());
        const auto first=ring.front();
        ring.insert(ring.begin()+1,Point(first.x,first.y+1e-8,first.z));
        validateL(ring,axis);
    }
    Math::SimplePolygonMesh mesh;
    const std::vector<Point> orderedL{{0,0,0},{3,0,0},{3,1,0},{1,1,0},{1,3,0},{0,3,0}};
    check(Math::TriangulateSimplePolygon(orderedL,mesh) &&
          mesh.indices==std::vector<std::uint32_t>{0,1,2,0,2,3,5,0,3,3,4,5},"first available ear index order");
    bool retainedOrder=mesh.vertices.size()==orderedL.size();
    for(std::size_t i=0;retainedOrder && i<orderedL.size();++i)
        retainedOrder=mesh.vertices[i].x==orderedL[i].x && mesh.vertices[i].y==orderedL[i].y && mesh.vertices[i].z==orderedL[i].z;
    check(retainedOrder,"retained vertex order");
    // A nonadjacent vertex blocks the first thin ear under areaEpsilon even though
    // it lies outside that triangle's box by more than distanceEpsilon.
    check(Math::TriangulateSimplePolygon({{1,0,0},{0,.0001,0},{-100,100,0},{-.00001,.00005,0},{0,0,0}},mesh) &&
          mesh.indices==std::vector<std::uint32_t>{1,2,3,0,1,3,0,3,4},"thin ear uses oriented-area tolerance");
    for(double gap : {5e-8,2e-7})
    {
        const bool valid=Math::TriangulateSimplePolygon({{0,0,0},{1,0,0},{1,1,0},{1+gap,0,0},{2,0,0},{2,2,0},{0,2,0}},mesh);
        check(gap>1e-7 ? valid && mesh.indices.size()==15 : !valid && mesh.vertices.empty() && mesh.indices.empty(),
              "nonadjacent collinear edges respect distance tolerance");
    }
    for(double height : {4e-12,2e-11})
    {
        const bool valid=Math::TriangulateSimplePolygon({{0,0,0},{4,0,0},{4,4,0},{2,4,0},{2,height,0},{0,4,0}},mesh);
        check(height>1e-11 ? valid && mesh.indices.size()==12 : !valid && mesh.vertices.empty() && mesh.indices.empty(),
              "near-edge contact respects area tolerance");
    }
    check(Math::TriangulateSimplePolygon({{0,0,0},{.001,0,0},{.001,.002,0},{0,.002,0}},mesh) &&
          mesh.vertices.size()==4 && std::abs(mesh.vertices[1].x-.001)<1e-15,"millimetre coordinates remain double");
    check(Math::TriangulateSimplePolygon({{0,0,0},{1,0,0},{2,0,0},{2,2,0},{0,2,0},{0,0,0}},mesh) &&
          mesh.indices.size()==6,"collinear intermediate point");
    check(!Math::TriangulateSimplePolygon({{0,0,0},{3,3,0},{0,3,0},{2,0,0}},mesh),"self intersection rejected");
    check(!Math::TriangulateSimplePolygon({{0,0,0},{3,0,0},{1,0,0},{3,3,0},{0,3,0}},mesh),"backtracking rejected");
    check(!Math::TriangulateSimplePolygon({{0,0,0},{4,0,0},{4,4,0},{2,4,0},{2,0,0},{0,4,0}},mesh) &&
          mesh.vertices.empty() && mesh.indices.empty(),"nonadjacent vertex touching an edge rejected and cleared");
    check(!Math::TriangulateSimplePolygon({{0,0,0},{4,0,0},{4,4,0},{0,4,0},{0,2,0},
          {3,2,0},{3,0,0},{1,0,0},{1,1,0},{0,1,0}},mesh) &&
          mesh.vertices.empty() && mesh.indices.empty(),"nonadjacent collinear overlap rejected and cleared");
    check(!Math::TriangulateSimplePolygon({{0,0,0},{1,0,0},{2,0,0}},mesh),"collinear ring rejected");
    check(!Math::TriangulateSimplePolygon({{0,0,0},{0,0,0},{0,0,0}},mesh),"coincident ring rejected");
    check(!Math::TriangulateSimplePolygon({{0,0,0},{1,0,0}},mesh),"short ring rejected");
    check(!Math::TriangulateSimplePolygon({{0,0,0},{1,0,0},{0,1,std::numeric_limits<double>::infinity()}},mesh),"nonfinite ring rejected");
    check(mesh.vertices.empty() && mesh.indices.empty(),"failed call clears stale output");
    return failures;
}
