#include <readK.h>
#include <deformer.h>
#include <solver.h>
#include <map>
#include <geom_view.h>

struct geo {
  meshTopo t;
  solver* s{};
  std::map<Node*, Point> storage;
  std::array<Point, 2> bb;
  std::vector<Node*> contour;
    
  void store() {
    for(auto n : t.nodes)
      storage[n] = n->shift;
  }

  void restore() {
    for(auto it : storage)
      it.first->shift = it.second;
  }

  void open(const char* filename) {
    t = readK(filename);
    contour.clear();
    for(auto e : t.sharedEdges) {
      if(!e->elements[1]) {
        e->nodes[0]->outer = true;
        e->nodes[1]->outer = true;
      }
    }
    for(auto n : t.nodes) {
      if(n->outer)
        contour.push_back(n);
    }
    bb = t.getBB();
  }
  
  void deform(int harms, double distortion, double angle, const Point& shift) {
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
  }
  
  void makeSolver(int n) {
    if(s) {
      delete s;
      s = nullptr;
    }
    s = new solver(n);
    s->init(t, bb);
  }
  
  void solve(int steps) {
    if(s)
      s->solve(steps);
  }
  
  void applyPreSolve() {
    if(s)
      s->applyTransform(false);
  }

  void applyPostSolve() {
    if(s)
      s->applyTransform(true);
  }

  void solveSimple(int iters) {
    std::vector<Point> solution(t.nodes.size());
    
    for(int iter=0;iter<iters;iter++) {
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

//debug  
  void wipe() {
    std::ofstream of("deform.txt");
    of.close();
  }
  
  void dump_input() {
    std::ofstream of("deform.txt", std::ios_base::app);
    of << "lines: inp\n";
    for(auto e : t.sharedEdges)
      of << *(e->nodes[0]) << ' ' << *(e->nodes[1]) << " (.5,.5,.5)\n";
    of.close();
  }

  void dump_shft() {
    std::ofstream of("deform.txt", std::ios_base::app);
    of << "lines: shft\n";
    for(auto e : t.sharedEdges)
      of << *(e->nodes[0]) + e->nodes[0]->shift << ' ' << *(e->nodes[1]) + e->nodes[1]->shift << " (.75,.75,.75)\n";
    of.close();
  }

  void dump_shft(double par, std::map<Node*, Point>* base=nullptr) {
    if(storage.size() != t.nodes.size())
      return;
    std::ofstream of("deform.txt", std::ios_base::app);
    
    of << "lines: shft_moving\n";
    
    auto mid = [&](const Point& p0, const Point& p1) {
      return (1. - par) * p0 + par * p1;
    };
    
    for(auto e : t.sharedEdges) {
      Node* n0 = e->nodes[0];
      Node* n1 = e->nodes[1];
      Point sh0 = base ? (*base)[n0] : storage[n0];
      Point sh1 = base ? (*base)[n1] : storage[n1];
      of << mid(*n0 + sh0, *n0 + n0->shift) << ' ' << mid(*n1 + sh1, *n1 + n1->shift) << " (.75,.75,.75)\n";
    }
    
    of.close();
  }
  
  void dump_tgtshft() {
    std::ofstream of("deform.txt", std::ios_base::app);
    of << "points: tgt\n";
    for(auto n : t.nodes) {
      if(n->outer)
        of << *n + n->targetShift << " 2.2 (1.,.0,.0)\n";
    }
    of.close();
  }

};

int main(int argc, char** argv) {
  geo g;
  geom_view gv;

  auto shotAndSave = [&]() {
    gv.reload();
    const char* fmt = "deform_%05d.png";
    static int count = 0;
    auto size = std::snprintf(nullptr, 0, fmt, count);
    std::string filename(size + 1, '\0');
    std::sprintf(&filename[0], fmt, count);
    gv.makeShot();
    std::vector<unsigned char> buff;
    int nx, ny;
    gv.getBuffer(nx, ny, buff);
    int nnx = nx / 2;
    int nny = ny / 2;
    int onx = (nx - nnx) / 2;
    int ony = (ny - nny) / 2;
    std::vector<unsigned char> crop_buff(nnx*nny*3);
    for(int j=0;j<nny;j++) {
      for(int i=0;i<nnx;i++) {
        for(int k=0;k<3;k++)
          crop_buff[(i+j*nnx)*3+k] = buff[((i+onx)+(j+ony)*nx)*3+k];
      }
    }
    geom_view::saveBufferAsPNG(nnx, nny, crop_buff, filename.c_str());
    std::cout << count << '\n';
    count++;
  };
  
  g.open(argv[1]);
  g.deform(3, 0.017, M_PI*.33, Point{.31, .22, .0});
  g.wipe();
  g.dump_input();
  g.dump_tgtshft();
  gv.setOffscreen(1600, 1600);
  gv.init("deform.txt");
  shotAndSave();

  double dt = 1./31.;

  std::vector<int> iterations = {1,4,8,16};
  for(int iteration_id=0; iteration_id<iterations.size(); iteration_id++) {
    const int& iteration = iterations[iteration_id];
    g.makeSolver(iteration);
    g.store();
    g.applyPreSolve();
    for(double t=dt; t<1.-1.e-3; t+=dt) {
      g.wipe();
      g.dump_input();
      g.dump_tgtshft();
      g.dump_shft(t);
      shotAndSave();
    }
    
    std::map<Node*, Point> tmp;
    for(auto n : g.t.nodes)
      tmp[n] = n->shift;
    
    if(g.s->activeSNs.size() > 1) {
      for(int k=0;k<4;k++) {
        g.store();
        g.solve(1);
        g.applyPostSolve();

        for(double t=dt; t<1.-1.e-3; t+=dt) {
          g.wipe();
          g.dump_input();
          g.dump_tgtshft();
          g.dump_shft(t, &tmp);
          shotAndSave();
        }
        
        for(auto n : g.t.nodes)
          tmp[n] = n->shift;
        
        g.restore();
      }
    }
    g.applyPostSolve();
  }
  
  for(int k=0;k<17;k++) {
    g.solveSimple(1);
    g.wipe();
    g.dump_input();
    g.dump_tgtshft();
    g.dump_shft();
    shotAndSave();
    shotAndSave();
    shotAndSave();
  }
  
}
