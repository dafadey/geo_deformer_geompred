#pragma once
#include <cmath>

double urand() {
  return (double) rand() / (double) RAND_MAX;
}

double curand() {
  return 1. - 2.*urand();
}

struct deformer {
  int n;
  std::vector<double> xamps;
  std::vector<double> yamps;
  std::vector<double> xphases;  
  std::vector<double> yphases;  
  deformer(int _n, double amp) : n(_n) {
    for(int i=0;i<n;i++) {
      for(int j=0;j<n;j++) {
        double f = double (i*i+j*j) / double(2*n*n);
        f = f == .0 ? 1. : f;
        xamps.push_back(1./std::pow(f,.3)*amp*urand());
        yamps.push_back(1./std::pow(f,.3)*amp*urand());
        xphases.push_back(urand()*2.*M_PI);
        yphases.push_back(urand()*2.*M_PI);
      }
    }
  }
  Point operator()(const Point& pt) const {
    double x=0;
    double y=0;
    for(int i=0;i<n;i++) {
      for(int j=0;j<n;j++) {
        int id = i+j*n;
        x += xamps[id]*std::sin(2.*M_PI*i*pt[0]+xphases[id])*std::sin(2.*M_PI*j*pt[1]+yphases[id]);
        y += yamps[id]*std::sin(2.*M_PI*i*pt[0]+xphases[id])*std::sin(2.*M_PI*j*pt[1]+yphases[id]);
      }
    }
    return Point{x,y,0};
  }
};
