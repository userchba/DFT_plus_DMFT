// @Copyright 2007 Kristjan Haule
// 

double Segment_ExponentSum(const OperatorChain& chain, int op_i, const function2D<NState>& state_evolution_left, const function1D<NState>& praStates,
			   const ClusterData& cluster, SegmentStates& states)
{ // Logarithm of the trace of a chain which differs from the current one only at operator op_i and later.
  const int VACUUM = 0; // when superstate are indexed from 1, vacuum state is 0
  const double smallest = -std::numeric_limits<double>::max();
  const vector<int>& candidates = states.Candidates(chain);
  static vector<double> exp_sum;
  exp_sum.assign(candidates.size(), smallest);
  int nsize = chain.op.size();

  double max_val=smallest;
  for (size_t i=0; i<candidates.size(); i++){
    int ist = candidates[i];
    // This product matrix element is zero. When pruned, all candidates survive and state_evolution_left is known only for some of them.
    if (!states.pruned && op_i>0 && state_evolution_left[ist].size()<op_i) continue;
    int istate = praStates[ist].istate;  // istate index superstates from 1 (vacuum = 0)
    double survived_exp_sum=0.0;
    for (int ip=0; ip<nsize; ++ip) {
      survived_exp_sum += -cluster.Enes[istate-1]*chain.dt[ip]; // for segments, there is only one exponent
      istate = cluster.Fi(chain.op[ip], istate);
      if (istate == VACUUM) break;
    }
    if (istate!=praStates[ist].istate) continue;
    survived_exp_sum += -cluster.Enes[istate-1]*chain.dt[nsize];
    exp_sum[i] = survived_exp_sum;
    if (survived_exp_sum>max_val) max_val=survived_exp_sum;
  }
  if (max_val==smallest) return smallest;       // no state survived
  double dval=0.0;
  for (size_t i=0; i<exp_sum.size(); i++){
    if (exp_sum[i]-max_val > -300) dval += exp(exp_sum[i]-max_val);
  }
  return max_val + log(dval);
}

double Segment_ComputeTryalExponentSum(const function2D<NState>& state_evolution_left, int op_i, const NOperators& Operators, const function1D<NState>& praStates, const ClusterData& cluster,
				       SegmentStates& states, int dsize, long long istep)
{
  static OperatorChain chain;
  Operators.GetTrialChain(chain, Operators.size()+dsize);
  return Segment_ExponentSum(chain, op_i, state_evolution_left, praStates, cluster, states);
}

double Segment_ComputeTryalExponentSumForExchange(int ip_a, int ip_b, const function2D<NState>& state_evolution_left, const NOperators& Operators, const function1D<NState>& praStates,
						  const ClusterData& cluster, SegmentStates& states, long long istep)
{
  static OperatorChain chain;
  Operators.GetChain(chain);
  swap(chain.op[ip_a], chain.op[ip_b]);
  return Segment_ExponentSum(chain, min(ip_a,ip_b), state_evolution_left, praStates, cluster, states);
}

Number Segment_UpdateStateEvolution(function2D<NState>& state_evolution_left, int op_i, const NOperators& Operators, const function1D<NState>& praStates, const ClusterData& cluster,
				    function1D<Number>& Trace, function2D<double>& Prob, SegmentStates& states, long long istep)
{ // Trace and Prob are kept zero for all states which are not in states.traced and states.occupied
  static OperatorChain chain;
  Operators.GetChain(chain);
  int nsize = chain.op.size();
  for (size_t i=0; i<states.occupied.size(); i++) Prob(states.occupied[i],0) = 0.0;
  for (size_t i=0; i<states.traced.size(); i++) Trace[states.traced[i]] = 0;
  states.traced = states.Candidates(chain);
  states.occupied.clear();

  Number ms=0;
  for (size_t i=0; i<states.traced.size(); i++){
    int ist = states.traced[i];
    if (!states.pruned && op_i>0 && state_evolution_left[ist].size()<op_i) continue;// this product matrix element is zero
    int istate = praStates[ist].istate;  // istate index superstates from 1 (vacuum = 0)
    bool survived=true;
    double mantisa=1;
    double survived_exp_sum=0.0;
    int ip=0;
    for (; ip<nsize; ++ip){                     // go over the all operators
      survived_exp_sum += -cluster.Enes[istate-1]*chain.dt[ip]; // This is like Evolve
      int iop = chain.op[ip];
      int new_istate = cluster.Fi(iop, istate);                 // This is the second part of apply
      state_evolution_left(ist,ip).istate=new_istate;
      if (new_istate == 0){
	survived=false;
	break;
      }
      mantisa *= cluster.FM(iop,istate)(0,0);          // This is like apply
      istate = new_istate;
    }
    if (survived && istate==praStates[ist].istate){
      survived_exp_sum += -cluster.Enes[istate-1]*chain.dt[nsize]; // This is like Evolve
      Trace[ist] = Number(mantisa, survived_exp_sum);
      ms += Trace[ist];
      ip++;
    }
    state_evolution_left[ist].resize(ip); // we have stored state evolution, remember the new size
  }

  if (nsize==0){
    states.occupied = states.Thermal();
    for (size_t i=0; i<states.occupied.size(); i++) Prob(states.occupied[i],0) = cluster.P_atom(states.occupied[i],0);
  }else{
    for (size_t i=0; i<states.traced.size(); i++){
      int ist = states.traced[i];
      double weight_of_chain = divide(Trace[ist],ms);
      if (abs(weight_of_chain)<1e-10) continue;
      for (int ip=0; ip<nsize-1; ++ip){                     // go over the all operators
	int istate = state_evolution_left(ist,ip).istate;
	Prob(istate-1,0) += weight_of_chain*(Operators.t(ip+1)-Operators.t(ip))/common::beta;
	states.occupied.push_back(istate-1);
      }
      Prob(ist,0) +=  weight_of_chain*(1-(Operators.t(nsize-1)-Operators.t(0))/common::beta);
      states.occupied.push_back(ist);
    }
    sort(states.occupied.begin(), states.occupied.end());
    states.occupied.erase(unique(states.occupied.begin(), states.occupied.end()), states.occupied.end());
  }
  return ms;
}


bool Segment_Try_Add_Cd_C_(int bfls, double& t_start, int bfle, double& t_end, const nIntervals& interval, long long istep)
{ // Only trial step // migh succeed or might not. This step should not modify the status of the system
  // This is very optimized routine which is called at every trial move when adding a kink.
  // Replaces the simple lookups in the table tries to determin if the matrix element is zero or not.
  if (bfls!=bfle) return false;
  if (interval.size()==0) return true;
  pair<double,double> ts = interval.Closest_Start_Times(bfls, t_start);
  if (ts.first==-common::beta && ts.second==-common::beta) return true;  // There is no kink of this type yet.
  pair<double,double> te = interval.Closest_End_Times(bfls, t_start);
  //if (t_start==t_end){
  //  t_end -= common::smallest_dt;
  //}
  if (t_end > t_start){
    if (te.first>ts.first && te.second>ts.second && t_end<ts.second) return true;
    if (te.first<ts.first && te.second<ts.second && t_end-common::beta>ts.first) return true;
    return false;
  }else{
    if (te.first<ts.first && te.second<ts.second && t_end>ts.first) return true;
    if (te.first>ts.first && te.second>ts.second && t_end+common::beta<ts.second) return true;
    return false;
  }
}

bool Segment_Try_Remove_C_Cd_(int bfle, int ie, int bfls, int is, const nIntervals& interval, long long istep)
{
  if (bfls!=bfle) return false;
  if (interval.size()==2) return true;

  double t_start = interval.time_s(is);
  double t_end = interval.time_e(ie);

  double ts0 = interval.PreviousTime(nIntervals::cd, is, true);
  double ts1 = interval.NextTime(nIntervals::cd, is, true);
  
  if (t_end > t_start){
    if (ts1 > t_end) return true;
    if (ts0 < t_end-common::beta) return true;
    return false;
  }else{
    if (ts0 < t_end) return true;
    if (ts1 > t_end+common::beta) return true;
    return false;
  }
}

bool Segment_Try_Move_(int bfl, int type, int to_move, double t_new, double t_old, double t_prev, double t_next, const nIntervals& interval, long long istep)
{
  pair<double,double> tn = (type==nIntervals::cd) ? interval.Closest_End_Times(bfl, t_old) : interval.Closest_Start_Times(bfl, t_old);
  if (tn.first < t_new && t_new < tn.second){
    return true;
  }else if(tn.first< t_new+common::beta && t_new+common::beta < tn.second){
    return true;
  }else if(tn.first< t_new-common::beta && t_new-common::beta < tn.second){
    return true;
  }else return false;
}

bool Segment_TryFlip(int iop_a, int iop_b, int op_a, double t_a, int op_b, double t_b, const NOperators& Operators, const function1D<NState>& praStates, const ClusterData& cluster, long long istep)
{
  /*
  const double small=1e-12;
  iop_a=-1, iop_b=-1;
  for (int ip=0; ip<Operators.size(); ++ip){  // go over all operators
    int op = Operators.typ(ip);
    double tc = Operators.t(ip);
    if (abs(tc-t_a)<small && op==op_a) iop_a=ip;
    if (abs(tc-t_b)<small && op==op_b) iop_b=ip;
  }
  if (iop_a<0 || iop_b<0) {cout<<istep<<" ERROR Could not determine position in Segment_TryFlip: iop_a="<<iop_a<<" iop_b="<<iop_b<<endl;}
  */
  
  int npra = praStates.size();
  int nsize = Operators.size();
  bool one_survived=false;
  for (int ist=0; ist<npra; ist++){
    int istate = praStates[ist].istate;  // istate index superstates from 1 (vacuum = 0)
    bool survived=true;
    
    int ip=0;
    for (; ip<nsize; ++ip){                     // go over the all operators
      //survived_exp_sum += Operators.exp_(ip)(istate,0); // This is like Evolve
      int op = Operators.typ(ip);
      double tc = Operators.t(ip);
      if (ip==iop_a) op=op_b;
      if (ip==iop_b) op=op_a;
      int new_istate = cluster.Fi(op, istate);                 // This is the second part of apply
      if (new_istate == 0){
	survived=false;
	break;
      }
      istate = new_istate;
    }
    if (survived && istate==praStates[ist].istate){
      one_survived=true;
    }
  }
  return one_survived;
}

void Segment_Get_N_at_Operator2(functionb<double>& Njc, int ip, const function1D<Number>& Trace, const Number& ms, const function2D<NState>& state_evolution_left,
				const NOperators& Operators, const function1D<NState>& praStates, const ClusterData& cluster, long long istep)
{
  Njc=0.0;
  for (int ist=0; ist<praStates.size(); ist++){
    double Zi = divide(Trace[ist],ms);
    if (fabs(Zi)>1e-10 && state_evolution_left[ist].size()>Operators.size()){
      int istate = (ip!=0) ? state_evolution_left[ist][ip-1].istate : praStates[ist].istate;
      for (int fl2=0; fl2<cluster.Nvfl; fl2++){
	switch (cluster.Njm_c(istate,fl2)){
	case 0: // nothing to add because N=0
	  break;
	case 1: // N is just an idenity. No need to multiply.
	  Njc[fl2] += Zi;
	  break;
	case 2: // N is not simple indentity or zero, hence we need to evaluate the product
	  break;
	  Njc[fl2] += Zi*cluster.Njm(istate,fl2)(0,0);
	}
      }
    }
  }
}
