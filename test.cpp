#include <readK.h>
#include <deformer.h>
#include <solver.h>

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


  //deform
  for(auto e : t.sharedEdges) {
    if(!e->elements[1]) {
      e->nodes[0]->outer = true;
      e->nodes[1]->outer = true;
    }
  }
  std::vector<Node*> contour;
  for(auto n : t.nodes)
  {
    if(n->outer)
      contour.push_back(n);
  }

  of.open("test.txt", std::ios_base::app);
  of << "points: input_contour\n";
  for(auto n : contour)
    of << *n << " 2.2 (0,1,0)\n";
  of.close();

  auto bb = t.getBB();
  Point box = bb[1] - bb[0];
  Point o = bb[0];
  double sz = std::max(std::max(box[0], box[1]), box[2]);
  
  deformer def(3, 0.017);
  
  def.xamps[0] = .64;
  def.yamps[0] = .22;
  def.xphases[0] = M_PI * .5;
  def.yphases[0] = M_PI * .5;
  
  for(auto n : contour) {
    auto p_def = (*n - o) / sz + def((*n - o) / sz);
    
    double x = p_def[0];
    double y = p_def[1];
    double alpha = 42./180.*M_PI;
    p_def = Point{x * std::cos(alpha) + y * std::sin(alpha), y * std::cos(alpha) - x * std::sin(alpha), p_def[2]};
    n->targetShift = (sz * Point{p_def[0] * 1.3, p_def[1] * 1.7, p_def[2]} + o) - *n;
  }
  
  of.open("test.txt", std::ios_base::app);
  of << "points: tgt_contour\n";
  for(auto n : contour)
    of << *n + n->targetShift << " 2.2 (1,0,0)\n";
  of.close();

  //solve for supernodes
  //make them first;
  std::vector<int> iterations = {1,4,8,16};
  for(int iteration_id=0; iteration_id<iterations.size(); iteration_id++) {
    const int& iteration = iterations[iteration_id];
    solver s(iteration);
    s.init(t, bb);
    s.applyTransform(false);
    of.open("test.txt", std::ios_base::app);
    of << "lines: all_" << iteration_id << ".0\n";
    for(auto e : t.sharedEdges)
      of << *(e->nodes[0]) + e->nodes[0]->shift << ' ' << *(e->nodes[1]) + e->nodes[1]->shift << " (.75,.75,.75)\n";
    of.close();

    if(s.activeSNs.size() > 1)
      s.solve(7);
    s.applyTransform(true);

    of.open("test.txt", std::ios_base::app);
    of << "lines: all_" << iteration_id << '\n';
    for(auto e : t.sharedEdges)
      of << *(e->nodes[0]) + e->nodes[0]->shift << ' ' << *(e->nodes[1]) + e->nodes[1]->shift << " (.75,.75,.75)\n";

    of << "points: pall_" << iteration_id << "\n";
    for(int i=0;i<s.activeSNs.size();i++) {
      auto sn = s.activeSNs[i];
      if(sn->outers.size()) {
        for(auto n : sn->inners)
          of << (*n) + n->shift << " 1.7 (1.,1.,.0)\n";
        for(auto n : sn->outers)
          of << (*n) + n->shift << " 1.7 (1.,.5,.0)\n";

        for(auto n : sn->inners)
          of << (*n) << " 1.7 (1.,1.,.0)\n";
        for(auto n : sn->outers)
          of << (*n) << " 1.7 (1.,.5,.0)\n";

      }
    }
    of.close();

  }

  //solve for regular nodes
  {
    std::vector<Point> solution(t.nodes.size());
    
    for(int iter=0;iter<22;iter++) {
      for(int i=0;i<t.nodes.size();i++)
        solution[i] = Point{.0,.0,.0};
      for(int i=0;i<t.nodes.size();i++) {
        auto n = t.nodes[i];
        if(n->outer)
          n->shift = n->targetShift;
        for(auto e : n->edges) {
          auto nb = e->nodes[0] == n ? e->nodes[1] : e->nodes[0];
          solution[i] = solution[i] + (nb->shift - n->shift) * .25;
        }
      }
      for(int i=0;i<t.nodes.size();i++) {
        auto n = t.nodes[i];
        n->shift = n->shift + solution[i];
      }
    }
    
  }
  of.open("test.txt", std::ios_base::app);
  of << "lines: all_final\n";
  for(auto e : t.sharedEdges)
    of << *(e->nodes[0]) + e->nodes[0]->shift << ' ' << *(e->nodes[1]) + e->nodes[1]->shift << " (1.,1.,1.)\n";
  of.close();
  
  return 0;

}
