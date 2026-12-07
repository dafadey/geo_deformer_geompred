#pragma once

#include <vector>

#include <point.h>

struct SEdge;

struct Node : public Point {
  std::vector<SEdge*> edges;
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
  
};
