#pragma once

typedef std::array<double, 4> transform_type;

struct superNode : public Point {
  using Point::Point;
  std::vector<superNode*> nbrs;
  bool empty{true};
  std::vector<Node*> inners;
  std::vector<Node*> outers;
  Point shift{.0, .0, .0};
  Point targetShift{.0, .0, .0};
  transform_type transform{1.,.0,.0,1.}; // transformation matrix
  
  std::array<Point, 2> box;
  
  void findTransformation(bool accountInners = true) { // calculates *this, shift and transform by outer nodes
    Point cm{.0,.0,.0};
    shift = Point{.0,.0,.0};
    if(!outers.size())
    {
      for(auto n : inners) {
        shift = shift + n->shift;
        cm = cm + *n;
      }
      cm = cm / (double) inners.size();
      for(int i=0;i<3;i++)
        (*this)[i] = cm[i];
      shift = shift / (double) inners.size(); 
      targetShift = shift;
      return;
    }
    
    int count=0;
    
    for(auto n : outers) {
      targetShift = targetShift + n->targetShift;
      shift = shift + n->shift;
      cm = cm + *n;
      count++;
    }
    if(accountInners) {
      for(auto n : inners) {
        cm = cm + *n;
        count++;
      }
    }
    cm = cm / (double) count;
    for(int i=0;i<3;i++)
      (*this)[i] = cm[i];
    shift = shift / (double) outers.size(); 
    targetShift = targetShift / (double) outers.size(); 

    //transformation
    
    //a00*xi + a01*yi - xi_new
    //a10*xi + a11*yi - yi_new
    
    /*
      d/da00 : xi(a00*xi + a01*yi - xi_new)
      a00 (xi^2) + a01 (xi yi) = xi_new * xi
      a00 (yi xi) + a01 (yi^2) = xi_new * yi
      
      a10 (xi^2) + a11 (xi yi) = yi_new * xi
      a10 (xi yi) + a11 (yi^2) = yi_new * yi
    */

    /*
      A00 x + A01 y = b0 | a11
      A10 x + A11 y = b1 | a01
      
      x = (b0 A11 - b1 A01) / (A00 A11 - A10 A01)
      y = (b1 A00 - b0 A10) / (A11 A00 - A01 A10)
    */

    std::array<double, 4> A {.0,.0,.0,.0};
    std::array<std::array<double, 2>, 2> b{{{.0,.0},{.0,.0}}}; 
    
    for(auto n : outers) {
      Point p = *n + n->shift - *this - shift;
      Point p_new = (*n + n->targetShift - (*this + targetShift));
      double xi_new = p_new[0];
      double yi_new = p_new[1];
      double xi = p[0];
      double yi = p[1];
      A[0] += xi*xi;
      A[1] += xi*yi;
      A[2] += xi*yi;
      A[3] += yi*yi;
      b[0][0] += xi_new * xi;
      b[0][1] += xi_new * yi;
      b[1][0] += yi_new * xi;
      b[1][1] += yi_new * yi;
    }
    double det_1 = 1. / (A[0]*A[3] - A[1] * A[2]);
    transform[0] = (b[0][0]*A[3] - b[0][1]*A[1]) * det_1;
    transform[1] = (b[0][1]*A[0] - b[0][0]*A[2]) * det_1;
    transform[2] = (b[1][0]*A[3] - b[1][1]*A[1]) * det_1;
    transform[3] = (b[1][1]*A[0] - b[1][0]*A[2]) * det_1;

  }

  void transformNode(Node* n) {
    Point pt = *n + n->shift - *this - shift;
    double x = pt[0] * transform[0] + pt[1] * transform[1];
    double y = pt[0] * transform[2] + pt[1] * transform[3];
    pt[0] = x;
    pt[1] = y;
    pt = pt + targetShift + *this;
    n->shift = pt - *n;
  }
  
  void applyTransform() {
    for(auto n : inners)
      transformNode(n);
    for(auto n : outers)
      transformNode(n);
  }
};


struct solver {
  int nsn;
  std::vector<superNode> superNodes;
  std::vector<Point> solution;
  std::vector<transform_type> solution_transform;
  std::vector<superNode*> activeSNs;
  
  solver(int _nsn) : nsn(_nsn) {
    superNodes.resize(nsn * nsn);
  }

  void init(meshTopo& t, const std::array<Point, 2>& bb) {
    for(auto n : t.nodes) {
      int i = (int) (((*n)[0] - bb[0][0])/(bb[1][0] - bb[0][0]) * (double) nsn);
      int j = (int) (((*n)[1] - bb[0][1])/(bb[1][1] - bb[0][1]) * (double) nsn);
      i = i < 0 ? 0 : i;
      j = j < 0 ? 0 : j;
      i = i >= nsn ? nsn-1 : i;
      j = j >= nsn ? nsn-1 : j;
      superNode* sn = &superNodes[i+j*nsn];
      double dx = (bb[1][0] - bb[0][0]) / (double) nsn;
      double dy = (bb[1][1] - bb[0][1]) / (double) nsn;
      
      sn->box = std::array<Point, 2>{{{(double) i * dx + bb[0][0], (double) j * dy + bb[0][1]}, {(double) (i+1) * dx + bb[0][0], (double) (j+1) * dy + bb[0][1]}}};
      
      if(n->outer)
        sn->outers.push_back(n);
      else
        sn->inners.push_back(n);
      sn->empty = false;
    }
    
    struct NBRS {
      int nsn;
      std::array<int, 6> ind;
      int &im = ind[0];
      int &i = ind[1];
      int &ip = ind[2];
      int &jm = ind[3];
      int &j = ind[4];
      int &jp = ind[5];
      NBRS(int _i, int _j, int _nsn) : nsn(_nsn) {
        i=_i;
        j=_j;
        im = i>0 ? i-1 : 0;
        jm = j>0 ? j-1 : 0;
        ip = i<nsn-1 ? i+1 : nsn-1;
        jp = j<nsn-1 ? j+1 : nsn-1;
      }
      int W() const {return im+j*nsn;}
      int E() const {return ip+j*nsn;}
      int S() const {return i+jm*nsn;}
      int N() const {return i+jp*nsn;}
      int getAddr(int ii, int jj) {return ind[ii+1] + ind[jj+4]*nsn;}
    };
    
    //merge small super nodes with nbr super nodes
    for(int j=0;j<nsn;j++) {
      for(int i=0;i<nsn;i++) {
        superNode& sn = superNodes[i+j*nsn];
        if(sn.empty)
          continue;
        if(sn.inners.size() == 0) {
          //dispatch to closest
          for(auto n_ptr : sn.outers) {
            const Node& n = *n_ptr;
            double dx0 = n[0] - sn.box[0][0];
            double dx1 = sn.box[1][0] - n[0];
            double dy0 = n[1] - sn.box[0][1];
            double dy1 = sn.box[1][1] - n[1];
            NBRS nbrs(i,j,nsn);
            int ii=0;
            int jj=0;
            if(std::min(dx0,dx1) < std::min(dy0,dy1))
              ii = dx0<dx1 ? -1 : 1;
            else
              jj = dy0<dy1 ? -1 : 1;
            superNodes[nbrs.getAddr(ii,jj)].outers.push_back(n_ptr);
          }
          //clean this supernode
          sn.outers.clear();
          sn.empty = true;
        }
      }
    }
    
    for(int j=0;j<nsn;j++) {
      for(int i=0;i<nsn;i++) {
        superNode* sn = &superNodes[i+j*nsn];
        if(sn->empty)
          continue;
        activeSNs.push_back(sn);
        //set nbrs
        NBRS nbrs(i,j,nsn);
        #define ADD(X) if(&X != sn && !X.empty) sn->nbrs.push_back(&X)
        ADD(superNodes[nbrs.W()]);
        ADD(superNodes[nbrs.E()]);
        ADD(superNodes[nbrs.S()]);
        ADD(superNodes[nbrs.N()]);
        #undef ADD
      }
    }

    solution.resize(activeSNs.size());
    solution_transform.resize(activeSNs.size(), {1.,.0,.0,1.});

    for(auto sn : activeSNs) {
      sn->findTransformation(superNodes.size() == 1 ? false : true);
      // if we have ne super node use only outer nodes to calculate transformation
      // thus is usefull iftarget transformation can be described with shift + linear matrix transformation
      //sn->applyTransform();
    }

  }
  
  void applyTransform(bool skip_outers) {
    for(auto sn : activeSNs) {
      if(skip_outers && sn->outers.size())
        continue;
      sn->applyTransform();
    }
  }
  
  void solve(int iter_count) {
    for(int iter=0;iter<iter_count;iter++) {
      for(int i=0;i<activeSNs.size();i++)
        solution[i] = Point{.0,.0,.0};
      for(int i=0;i<activeSNs.size();i++) {
        auto sn = activeSNs[i];
        if(sn->outers.size())
          continue;
        for(auto nb : sn->nbrs) {
          solution[i] = solution[i] + (nb->targetShift - sn->targetShift) * .25;
          for(int k=0;k<solution_transform[i].size();k++)
            solution_transform[i][k] += (nb->transform[k] - sn->transform[k]) * .25;
        }
      }

      for(int i=0;i<activeSNs.size();i++) {
        auto sn = activeSNs[i];
        if(sn->outers.size())
          continue;
        sn->targetShift = sn->targetShift + solution[i];
        sn->transform = solution_transform[i];
      }
    }
/*
    for(auto sn : activeSNs) {
      if(sn->outers.size())
        continue;
      sn->applyTransform();
    }
*/
  }
};
