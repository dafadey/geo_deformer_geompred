#include <fstream>
#include <iostream>
#include <vector>
#include <cmath>

#include <point.h>

#include "deformer.h"

struct tEdge;

struct tPoint : public Point {
  using Point::Point;
  std::vector<tEdge*> edges;
  Point shift{0,0,0};
  bool bc{};
};

struct tEdge {
  std::array<tPoint*, 2> pt;
};

struct tMesh {
  std::vector<tPoint*> pts;
  std::vector<tEdge*> edges;
};

int main(int argc, char** argv) {
  int nx=64;
  int ny=64;
  double Dx=1.1;
  double Dy=0.7;
  tMesh mesh;
  //create quad mesh:
  for(int j=0;j<=ny;j++) {
    for(int i=0;i<=nx;i++) {
      tPoint* pt = new tPoint;
      (*pt)[0] = Dx*(double)i/(double)nx;
      (*pt)[1] = Dy*(double)j/(double)ny;
      (*pt)[2] = 0;
      mesh.pts.push_back(pt);
    }
  }

  //horizontal:
  for(int j=0;j<=ny;j++) {
    for(int i=0;i<nx;i++) {
      tEdge* e = new tEdge;
      e->pt[0] = mesh.pts[j*(nx+1)+i];
      e->pt[1] = mesh.pts[j*(nx+1)+i+1];
      mesh.edges.push_back(e);
    }
  }

  //vertical
  for(int j=0;j<ny;j++) {
    for(int i=0;i<=nx;i++) {
      tEdge* e = new tEdge;
      e->pt[0] = mesh.pts[j*(nx+1)+i];
      e->pt[1] = mesh.pts[(j+1)*(nx+1)+i];
      mesh.edges.push_back(e);
    }
  }

  //point to edge connectivity
  for(auto e : mesh.edges)
  {
    e->pt[0]->edges.push_back(e);
    e->pt[1]->edges.push_back(e);
  }
  
  std::cout << "mesh pts:" << mesh.pts.size() << " mesh edges: " << mesh.edges.size() << '\n';
  
  //topology is done!
  std::ofstream of("test.txt");
  of << "points: all\n";
  for(auto& p : mesh.pts)
    of << (*p + p->shift) << " 3.3 (1,0,0)\n";
  of << "lines: all\n";
  for(auto& e : mesh.edges)
    of << (*(e->pt[0]) + e->pt[0]->shift) << ' ' << (*(e->pt[1]) + e->pt[1]->shift) << '\n';
  of.close();
  
  
  //deform
  deformer d(3, 0.031);
  double alpha = 33./180.*M_PI;
  if(argc>2)
    alpha = atof(argv[2])/180.*M_PI;
  for(auto pt : mesh.pts) {
    if(pt->edges.size() < 4) {
      //pt->shift = d(*pt);//pt->shift + Point{curand()*.01, curand()*.01, 0};
      std::cout << *pt << '\n';
      auto s = d(*pt);
      std::cout << s << '\n';
      double x0 = (*pt)[0];
      double y0 = (*pt)[1];

      double x = (*pt)[0]+s[0];
      double y = (*pt)[1]+s[1];
      //pt->shift = pt->shift + Point{x*std::cos(alpha)+y*std::sin(alpha)-x, y*std::cos(alpha)-x*std::sin(alpha)-y, .0};
      double x1 = x*std::cos(alpha)+y*std::sin(alpha);
      double y1 = y*std::cos(alpha)-x*std::sin(alpha);
      pt->shift = Point{x1, y1, .0} - Point{x0, y0, .0};
      pt->bc = true;
    }
  }

  of.open("test_deform.txt");
  of << "points: all\n";
  for(auto& p : mesh.pts)
    of << (*p + p->shift) << " 3.3 " << (p->bc ? "(1,0,0)" : "(0,.7,0)") << '\n';
  of << "lines: all\n";
  for(auto& e : mesh.edges)
    of << (*(e->pt[0]) + e->pt[0]->shift) << ' ' << (*(e->pt[1]) + e->pt[1]->shift) << '\n';
  of.close();

  //solve
  std::vector<Point> dv(mesh.edges.size());
  
  double step = .25;
  
  int steps=111;
  
  if(argc>1)
    steps = atoi(argv[1]);
  
  for(int i=0;i<steps;i++)
  {
    for(int i=0;i<mesh.edges.size();i++) {
      auto& e  = *mesh.edges[i];
      dv[i] = e.pt[1]->shift - e.pt[0]->shift;
    }

    for(int i=0;i<mesh.edges.size();i++) {
      auto& e  = *mesh.edges[i];
      if(!e.pt[0]->bc)
        e.pt[0]->shift = e.pt[0]->shift + dv[i] * step;
      if(!e.pt[1]->bc)
        e.pt[1]->shift = e.pt[1]->shift - dv[i] * step;
    }
  }
  
  of.open("test_eq.txt");
  of << "points: all\n";
  for(auto& p : mesh.pts)
    of << (*p + p->shift) << " 3.3 " << (p->bc ? "(1,0,0)" : "(0,.7,0)") << '\n';
  of << "lines: all\n";
  for(auto& e : mesh.edges)
    of << (*(e->pt[0]) + e->pt[0]->shift) << ' ' << (*(e->pt[1]) + e->pt[1]->shift) << '\n';
  of.close();
  
  return 0;
}
