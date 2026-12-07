#include <readK.h>

void spread(Node* nd, int dom, int count) {
  std::vector<Node*> front;
  front.push_back(nd);
  nd->domain = dom;
  for(int i=0;i<count;i++) {
    std::vector<Node*> newFront;
    for(auto fn : front) {
      for(auto e : fn->edges) {
        for(int ni=0;ni<2;ni++) {
          if(e->nodes[ni]->domain == -1)
          {
            newFront.push_back(e->nodes[ni]);
            e->nodes[ni]->domain = dom;
          }
        }
      }
    }
    front = newFront;
  }
}

void spread(Element* el, int dom, int count) {
  std::vector<Element*> front;
  front.push_back(el);
  el->domain = dom;
  for(int i=0;i<count;i++) {
    std::vector<Element*> newFront;
    for(auto fe : front) {
      for(auto e : fe->edges) {
        auto nb_el = e.first->elements[0]->domain==-1 ? e.first->elements[0] : e.first->elements[1];
        if(!nb_el || nb_el->domain != -1)
          continue;
        newFront.push_back(nb_el);
        nb_el->domain = dom;
      }
    }
    front = newFront;
  }
}

std::string color(int dom) {
  double r = double(((dom+33847)*32324+13847) % 256)/256.;
  double g = double(((dom+33847)*33324+13847) % 256)/256.;
  double b = double(((dom+33847)*31324+13847) % 256)/256.;
  return '(' + std::to_string(r) + ',' + std::to_string(g) + ',' + std::to_string(b) + ')';
}

int main(int argc, char** argv) {
  meshTopo t = readK(argv[1]);

  int dom=0;
/*
  for(auto e : t.sharedEdges) {
    if(!e->elements[1] && e->nodes[0]->domain == -1) {
      spread(e->nodes[0], dom, 13);
      dom++;
    }
  }
*/
  for(auto e : t.sharedEdges) {
    if(!e->elements[1] && e->elements[0]->domain == -1) {
      spread(e->elements[0], dom, 13);
      dom++;
    }
  }

  for(auto el : t.elements) {
    if(el->domain == -1)
      continue;
    for(auto oe : el->edges) {
      oe.first->nodes[0]->domain = el->domain;
      oe.first->nodes[1]->domain = el->domain;
    }
  }

  
  std::ofstream of("test.txt");
  of << "points: all\n";
  for(auto n : t.nodes)
    of << *n << " 1.3 " << (n->domain==-1 ? "(1,1,1)" : color(n->domain))<< '\n';
  of << "lines: se\n";
  for(auto e : t.sharedEdges) {
    of << *(e->nodes[0]) << ' ' << *(e->nodes[1]) << ' ' << (e->elements[1] ? "(.5,.5,.5)" : "(0,.7,0)") << '\n';
  }
  of.close();
  
  
  //make domains
  return 0;

  
}
