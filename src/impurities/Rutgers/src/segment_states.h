// Selection of the atomic states which contribute to the local trace in the segment picture.
//
// For a density-density interaction the energy of an atomic state is
//   E(s) = E0 + sum_a eps_a n_a + sum_{a<b} U_ab n_a n_b,
// and the operators in the chain fix the occupation of every orbital they act on. Only the
// occupations of the remaining (spectator) orbitals are free. Filling spectator b changes the
// logarithm of the weight by
//   d_b = -beta*eps_b - sum_{a on chain} U_ab*L_a - beta*sum_{filled spectators c} U_bc,
// where L_a is the time orbital a is occupied. When all U_ab>=0, d_b can only decrease as more
// spectators are filled, hence the sum of the positive d_b bounds a whole branch of occupations
// from above. A depth-first search with this bound finds all states whose weight is within
// exp(-log_cutoff) of the largest one without visiting all 2^N states.
//
// For any other atomic problem all states are kept, and nothing is neglected.
class SegmentStates{
  static const int max_flavors = 30;
  const ClusterData& cluster;
  int nsize, nfl;
  vector<double> eps, U;                        // one- and two-body part of the atomic energies
  vector<int> all, thermal;                     // all states, and those present in the bare atom
  vector<int> candidates;
  vector<pair<double,int> > found;              // logarithm of the weight and occupied spectators
  double best;                                  // largest logarithm of the weight found so far
public:
  bool pruned;                                  // false if all states have to be visited
  vector<int> traced;                           // states for which Trace might be nonzero
  vector<int> occupied;                         // states for which Prob might be nonzero

  SegmentStates(const ClusterData& cluster_, bool prune);
  const vector<int>& Candidates(const OperatorChain& chain); // sorted list of states contributing to the trace
  const vector<int>& Thermal() const {return thermal;}
  void SetAll(){traced = all; occupied = all;}  // needed after Trace and Prob are computed for all states
private:
  static double log_cutoff(){return 60.;}       // exp(-60)~1e-26 is below the precision of the sum, even for 2^14 states
  bool DensityDensity();
  void Search(int filled, double logw, int start, const double* gain, const int* spectators, int n);
};

inline SegmentStates::SegmentStates(const ClusterData& cluster_, bool prune) :
  cluster(cluster_), nsize(cluster_.nsize), nfl(cluster_.N_flavors), best(0), pruned(false)
{
  for (int ist=0; ist<nsize; ist++){
    all.push_back(ist);
    if (cluster.P_atom(ist,0)>1e-30) thermal.push_back(ist);
  }
  if (prune) pruned = DensityDensity();
  SetAll();
}

inline bool SegmentStates::DensityDensity()
{ // Checks that bit b of the state index is the occupation of orbital b, and that energies are pairwise additive with U>=0.
  if (nfl>max_flavors || nsize!=(1<<nfl) || cluster.Enes.size()<nsize) return false;
  double E0 = cluster.Enes[0];
  eps.resize(nfl);
  U.assign(nfl*nfl,0.0);
  for (int a=0; a<nfl; a++) eps[a] = cluster.Enes[1<<a]-E0;
  for (int a=0; a<nfl; a++)
    for (int b=0; b<nfl; b++){
      if (a==b) continue;
      U[a*nfl+b] = cluster.Enes[(1<<a)|(1<<b)]-E0-eps[a]-eps[b];
      if (U[a*nfl+b]<0) return false;
    }
  for (int s=0; s<nsize; s++){
    double E = E0;
    for (int a=0; a<nfl; a++){
      bool full = s & (1<<a);
      int added = full ? 0 : (s|(1<<a))+1;      // superstates are indexed from 1, vacuum is 0
      int removed = full ? (s^(1<<a))+1 : 0;
      if (cluster.Fi(2*a,s+1)!=added || cluster.Fi(2*a+1,s+1)!=removed) return false;
      if (!full) continue;
      E += eps[a];
      for (int b=0; b<a; b++) if (s & (1<<b)) E += U[a*nfl+b];
    }
    if (fabs(E-cluster.Enes[s])>1e-9*(1+fabs(E))) return false;
  }
  return true;
}

inline void SegmentStates::Search(int filled, double logw, int start, const double* gain, const int* spectators, int n)
{
  found.push_back(make_pair(logw,filled));
  if (logw>best) best = logw;
  double new_gain[max_flavors];
  for (int i=start; i<n; i++){
    int b = spectators[i];
    double bound = logw+gain[i];
    for (int j=i+1; j<n; j++){
      new_gain[j] = gain[j]-common::beta*U[b*nfl+spectators[j]];
      if (new_gain[j]>0) bound += new_gain[j];
    }
    if (bound<best-log_cutoff()) continue;
    Search(filled|(1<<b), logw+gain[i], i+1, new_gain, spectators, n);
  }
}

inline const vector<int>& SegmentStates::Candidates(const OperatorChain& chain)
{
  if (!pruned) return all;
  candidates.clear();
  int nop = chain.op.size();
  // The first operator of each orbital determines its occupation at time zero
  int active=0, start=0;
  int orbitals[max_flavors], norb=0;            // orbitals on which the chain acts
  double filled_time[max_flavors];
  for (int ip=0; ip<nop; ip++){
    int b = chain.op[ip]/2;
    if (active & (1<<b)) continue;
    active |= 1<<b;
    if (chain.op[ip]%2) start |= 1<<b;          // odd is destruction operator
    orbitals[norb++] = b;
    filled_time[b] = 0;
  }
  int occ = start;
  double tau = 0;
  for (int ip=0; ip<nop; ip++){
    int b = chain.op[ip]/2;
    bool destruction = chain.op[ip]%2;
    if (destruction != bool(occ & (1<<b))) return candidates; // Pauli principle, trace vanishes
    tau += chain.dt[ip];
    filled_time[b] += destruction ? tau : -tau;
    occ ^= 1<<b;
  }
  if (occ!=start) return candidates;            // not periodic, trace vanishes
  for (int i=0; i<norb; i++) if (start & (1<<orbitals[i])) filled_time[orbitals[i]] += common::beta;

  int spectators[max_flavors], n=0;
  double gain[max_flavors];
  for (int b=0; b<nfl; b++){
    if (active & (1<<b)) continue;
    gain[n] = -common::beta*eps[b];
    for (int i=0; i<norb; i++) gain[n] -= U[b*nfl+orbitals[i]]*filled_time[orbitals[i]];
    spectators[n++] = b;
  }
  found.clear();
  best = -std::numeric_limits<double>::max();
  Search(0, 0.0, 0, gain, spectators, n);
  for (size_t i=0; i<found.size(); i++)
    if (found[i].first>=best-log_cutoff()) candidates.push_back(start|found[i].second);
  sort(candidates.begin(), candidates.end());   // keeps the order of summation
  return candidates;
}
