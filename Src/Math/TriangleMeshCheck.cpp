#include <Math/TriangleMesh.h>
#include <limits>

int CheckTriangleMesh()
{
    using Point = std::array<double, 3>;
    using Vertex = std::array<float, 3>;
    const double infinity = std::numeric_limits<double>::infinity();
    const double nan = std::numeric_limits<double>::quiet_NaN();
    int failures = 0;
    const auto check = [&](bool passed) { if(!passed) ++failures; };
    std::vector<Vertex> vertices{{0,0,0}, {1,0,0}, {0,1,0}, {0,0,2}, {1,0,2}, {0,1,2}};
    std::vector<std::uint32_t> indices{0,1,2, 3,4,5};
    Math::TriangleMeshIndex mesh;
    double nearest = infinity;
    check(!mesh.Intersect(vertices, indices, Point{0.25,0.25,10}, Point{0,0,-1}, nearest) && nearest == infinity);
    mesh.Build(vertices, indices);
    check(mesh.Intersect(vertices, indices, Point{0.25,0.25,10}, Point{0,0,-1}, nearest) && nearest == 8.0);
    nearest = infinity;
    check(mesh.Intersect(vertices, indices, Point{0,0,10}, Point{0,0,-2}, nearest) && nearest == 4.0);
    nearest = infinity;
    check(mesh.Intersect(vertices, indices, Point{0.5,0.5,10}, Point{0,0,-1}, nearest) && nearest == 8.0);
    nearest = 7.0;
    check(!mesh.Intersect(vertices, indices, Point{0.25,0.25,10}, Point{0,0,-1}, nearest) && nearest == 7.0);
    nearest = infinity;
    check(!mesh.Intersect(vertices, indices, Point{2,2,10}, Point{0,0,-1}, nearest) && nearest == infinity);
    check(!mesh.Intersect(vertices, indices, Point{0.25,0.25,10}, Point{0,0,1}, nearest));
    check(!mesh.Intersect(vertices, indices, Point{nan,0,10}, Point{0,0,-1}, nearest));
    check(!mesh.Intersect(vertices, indices, Point{0,0,10}, Point{0,0,0}, nearest));
    check(!mesh.Intersect(vertices, indices, Point{0,0,10}, Point{0,0,infinity}, nearest));
    nearest = nan;
    check(!mesh.Intersect(vertices, indices, Point{0,0,10}, Point{0,0,-1}, nearest) && std::isnan(nearest));
    nearest = infinity;
    std::vector<std::uint32_t> single{0,1,2};
    mesh.Build(vertices, single);
    single[0] = std::numeric_limits<std::uint32_t>::max();
    check(!mesh.Intersect(vertices, single, Point{0.25,0.25,10}, Point{0,0,-1}, nearest));
    mesh.Build(vertices, single);
    check(!mesh.Intersect(vertices, single, Point{0.25,0.25,10}, Point{0,0,-1}, nearest));
    mesh.Build(vertices, std::vector<std::uint32_t>{0,1});
    check(!mesh.Intersect(vertices, indices, Point{0.25,0.25,10}, Point{0,0,-1}, nearest));
    mesh.Build(std::vector<Vertex>{}, std::vector<std::uint32_t>{});
    check(!mesh.Intersect(vertices, indices, Point{0.25,0.25,10}, Point{0,0,-1}, nearest));
    vertices[0][0] = std::numeric_limits<float>::quiet_NaN();
    mesh.Build(vertices, indices);
    check(!mesh.Intersect(vertices, indices, Point{0.25,0.25,10}, Point{0,0,-1}, nearest));
    vertices[0][0] = 0;
    mesh.Build(vertices, indices);
    check(!mesh.Intersect(std::vector<Vertex>{}, indices, Point{0,0,10}, Point{0,0,-1}, nearest));
    std::vector<Vertex> layered;
    std::vector<std::uint32_t> faces;
    for(std::uint32_t z = 0; z < 12; ++z)
    {
        layered.push_back(Vertex{0,0,float(z)});
        layered.push_back(Vertex{1,0,float(z)});
        layered.push_back(Vertex{0,1,float(z)});
        faces.insert(faces.end(), {z*3, z*3+1, z*3+2});
    }
    mesh.Build(layered, faces);
    nearest = infinity;
    check(mesh.Intersect(layered, faces, Point{0.25,0.25,12}, Point{0,0,-1}, nearest) && nearest == 1.0);
    // Exercise actual tree branches against the public triangle primitive,
    // including shared edges, vertices, oblique rays and finite upper bounds.
    for(const Point& origin : {Point{.25,.25,12}, Point{.5,.5,12}, Point{0,0,12},
        Point{.25,.25,5.5}, Point{2,2,12}})
        for(const Point& direction : {Point{0,0,-2}, Point{.05,0,-1}, Point{0,0,1}})
            for(double bound : {infinity, .1, 4.0})
            {
                double direct = bound, indexed = bound;
                bool directHit = false;
                for(std::size_t i = 0; i < faces.size(); i += 3)
                    directHit = Math::IntersectRayTriangle(origin,direction,layered[faces[i]],
                        layered[faces[i+1]],layered[faces[i+2]],direct) || directHit;
                const bool indexedHit = mesh.Intersect(layered,faces,origin,direction,indexed);
                check(indexedHit == directHit && indexed == direct);
            }

    // Barycentric bounds slack follows mesh scale, with no metre assumption.
    for(double scale : {1e-6, 1e9})
    {
        std::vector<Point> scaled{{0,0,0}, {scale,0,0}, {0,scale,0}};
        std::vector<std::uint32_t> face{0,1,2};
        mesh.Build(scaled, face);
        nearest = infinity;
        check(mesh.Intersect(scaled, face, Point{-scale*5e-8,scale*0.25,scale}, Point{0,0,-1}, nearest));
        nearest = infinity;
        check(!mesh.Intersect(scaled, face, Point{-scale*2e-7,scale*0.25,scale}, Point{0,0,-1}, nearest));
    }

    // Preserve the old background path's absolute determinant and >1 cm rule,
    // while a local display mesh accepts t=0 and a relative determinant.
    Math::RayTriangleTolerance background;
    background.determinant = 1e-10;
    background.relativeDeterminant = false;
    background.inclusiveDeterminantThreshold = false;
    background.minimumDistance = 0.01;
    background.includeMinimumDistance = false;
    const Point a{0,0,0}, b{1,0,0}, c{0,1,0}, ray{0,0,-1};
    nearest = infinity;
    check(Math::IntersectRayTriangle(Point{0.25,0.25,0}, ray, a,b,c,nearest) && nearest == 0.0);
    nearest = infinity;
    check(!Math::IntersectRayTriangle(Point{0.25,0.25,0.01}, ray, a,b,c,nearest,background) && nearest == infinity);
    check(Math::IntersectRayTriangle(Point{0.25,0.25,0.011}, ray, a,b,c,nearest,background) && nearest == 0.011);
    nearest = infinity;
    const Point tinyB{1e-6,0,0}, tinyC{0,1e-6,0}, tinyEye{2e-7,2e-7,1};
    check(Math::IntersectRayTriangle(tinyEye,ray,a,tinyB,tinyC,nearest));
    nearest = infinity;
    check(!Math::IntersectRayTriangle(tinyEye,ray,a,tinyB,tinyC,nearest,background));
    check(Math::IntersectRayTriangle(Point{0,0,1},ray,a,Point{1e-10,0,0},c,nearest,background));
    nearest = infinity;
    check(!Math::IntersectRayTriangle(Point{0,0,1},ray,a,a,c,nearest) && nearest == infinity);
    // A surface-height query uses an infinite line and retains signed hits.
    Math::TriangleTolerance heightTolerance;
    heightTolerance.determinant = 1e-12;
    heightTolerance.relativeDeterminant = false;
    heightTolerance.inclusiveDeterminantThreshold = false;
    const Point up{0,0,1};
    double parameter = 42.0;
    check(Math::IntersectLineTriangle(Point{0.25,0.25,3},up,a,b,c,parameter,heightTolerance) && parameter == -3.0);
    check(Math::IntersectLineTriangle(Point{0.25,0.25,0},up,a,b,c,parameter,heightTolerance) && parameter == 0.0);
    check(Math::IntersectLineTriangle(Point{0.25,0.25,-4},up,a,b,c,parameter,heightTolerance) && parameter == 4.0);
    nearest = infinity;
    check(!Math::IntersectRayTriangle(Point{0.25,0.25,3},up,a,b,c,nearest) && nearest == infinity);
    check(Math::IntersectRayTriangle(Point{0.25,0.25,-4},up,a,b,c,nearest) && nearest == 4.0);
    nearest = infinity;
    check(Math::IntersectLineTriangle(Point{0.25,0.25,-0.005},up,a,b,c,parameter,heightTolerance) && parameter == 0.005);
    check(!Math::IntersectRayTriangle(Point{0.25,0.25,-0.005},up,a,b,c,nearest,background) && nearest == infinity);
    parameter = 42.0;
    check(!Math::IntersectLineTriangle(Point{2,2,3},up,a,b,c,parameter,heightTolerance) && parameter == 42.0);
    check(!Math::IntersectLineTriangle(Point{0,0,3},up,a,a,c,parameter,heightTolerance) && parameter == 42.0);
    check(!Math::IntersectLineTriangle(Point{0,0,3},Point{1,0,0},a,b,c,parameter,heightTolerance) && parameter == 42.0);
    check(!Math::IntersectLineTriangle(Point{nan,0,3},up,a,b,c,parameter,heightTolerance) && parameter == 42.0);
    check(!Math::IntersectLineTriangle(Point{0,0,3},up,a,Point{1e-13,0,0},c,parameter,heightTolerance) && parameter == 42.0);
    check(Math::IntersectLineTriangle(Point{0,0,3},up,a,Point{1e-12,0,0},c,parameter,heightTolerance) && std::abs(parameter + 3.0) <= 1e-12);
    return failures;
}
