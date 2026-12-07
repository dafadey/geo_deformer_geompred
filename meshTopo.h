#pragma once

#include <vector>
#include <limits>

#include <point.h>

struct SEdge;

struct Node : public Point {
  std::vector<SEdge*> edges;
  bool outer{false};
  Point shift{.0, .0, .0};
  Point targetShift{.0, .0, .0};
  int domain{-1};
};

struct Element;

struct SEdge {
  std::array<Node*,2> nodes{nullptr, nullptr};
  std::array<Element*,2> elements{nullptr, nullptr};
};

typedef std::pair<SEdge*, bool> OEdge;

struct Element {
  std::vector<OEdge> edges;
  int domain{-1};
};

struct meshTopo {
  std::vector<Node*> nodes;
  std::vector<SEdge*> sharedEdges;
  std::vector<Element*> elements;
  
  SEdge* findSEdge(const Node* n0, const Node* n1) const {
    for(auto e0 : n0->edges) {
      for(auto e1 : n1->edges) {
        if(e0 == e1) {
          return e0;
        }
      }
    }
    return nullptr;
  }
  
  std::array<Point, 2> getBB() const { // min, max;
    std::array<Point, 2> bb;
    bb[0] = Point{std::numeric_limits<double>::max(), std::numeric_limits<double>::max(), std::numeric_limits<double>::max()};
    bb[1] = Point{-std::numeric_limits<double>::max(), -std::numeric_limits<double>::max(), -std::numeric_limits<double>::max()};
    for(auto n : nodes) {
      for(int i=0;i<3;i++) {
        bb[0][i] = std::min(bb[0][i], (*n)[i]);
        bb[1][i] = std::max(bb[1][i], (*n)[i]);
      }
    }
    return bb;
  }
  
};
