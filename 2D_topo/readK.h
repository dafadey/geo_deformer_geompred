#pragma once

#include <iostream>
#include <fstream>
#include <string>
#include <map>

#include <meshTopo.h>

std::vector<double> getItems(const std::string& s) {
  std::vector<double> res;
  std::string is;
  for(int i=0;i<=s.size();i++) {
    if(s[i] == ',' || s[i] == 0) {
      res.push_back(atof(is.c_str()));
      is.clear();
      continue;
    }
    if(s[i] != ' ')
      is += s[i];
  }
  return res;
}

meshTopo readK(const char* filename) {
  meshTopo t;
  std::ifstream inf(filename);
  std::string s;
  int stage = -2; // -2 undef -1 end 0 nodes 1 elements
  std::map<int, Node*> nodeMap;
  while(true) {
    getline(inf, s);
    
    if(!s.empty()) {
      if(s[0] == '*') {
        if(s=="*NODE")
          stage = 0;
        else if(s=="*ELEMENT_SHELL")
          stage = 1;
        else if(s=="*END")
          stage = -1;
      } else {
        auto items = getItems(s);
        if(stage == 0) {
          auto newNode = new Node{items[1], items[2], items[3]};
          t.nodes.push_back(newNode);
          nodeMap[(int) items[0]] = newNode;
        }
        if(stage == 1) {
          auto el = new Element;
          t.elements.push_back(el);
          std::array<int, 4> nodes{(int) items[2], (int) items[3], (int) items[4], (int) items[5]};
          int count = 4;
          for(int i=0;i<count;i++) {
            auto n0 = nodeMap[nodes[i]];
            auto n1 = nodeMap[nodes[(i + 1) % count]];
            auto se = t.findSEdge(n0, n1);
            if(!se) {
              se = new SEdge;
              se->nodes[0] = n0;
              se->nodes[1] = n1;
              n0->edges.push_back(se);
              n1->edges.push_back(se);
              t.sharedEdges.push_back(se);
            }
            el->edges.push_back(OEdge(se, se->nodes[0] == n0));
            if(!se->elements[0])
              se->elements[0] = el;
            else
              se->elements[1] = el;
          }
        }
      }
    }
    
    if(inf.eof())
      break;
  }
  inf.close();
  return t;
}
