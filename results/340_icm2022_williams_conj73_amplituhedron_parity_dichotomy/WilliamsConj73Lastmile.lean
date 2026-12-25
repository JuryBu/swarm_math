import Init
set_option autoImplicit false
namespace Williams73
/- Cyclic word normal form. Cut at one I-only bead. S-beads are ranked 0..N-1.
   The first and last S-only beads have ranks a and E=a+h+1.
   All S-beads outside [a,E] are shared. mid lists the shared ranks in
   (a,E). ext is the list (with multiplicity) of slots of the OTHER
   I-only beads: slot g follows g S-beads. The cut bead is slot zero.
   Nonparticipating beads and the order within each slot are immaterial.
   Every cyclic pair with |S|=k+m, k>0, I not contained in S has at
   least two S-only beads, so admits this encoding. -/
structure Diagram where
  a : Nat
  h : Nat
  b : Nat
  k : Nat
  mid : List Nat
  ext : List Nat
  kp : 0 < k
  balance : k + (a+b+mid.length+ext.length+1) = a+h+b+2
  inside : ∀ i ∈ mid, a < i ∧ i < a+h+1
  distinct : mid.Nodup
  slots : ∀ g ∈ ext, g ≤ a+h+b+2

/- The cut-word encoding is exhaustive, not a bound on n. True means an
   S-bead also belongs to I; false means S-only. ext keeps multiplicities. -/
private theorem firstBlue (w : List Bool) (h : false ∈ w) :
    ∃ a t, w = List.replicate a true ++ false::t := by
  induction w with
  | nil => simp at h
  | cons x w ih =>
    cases x with
    | false => exact ⟨0,w,rfl⟩
    | true =>
      obtain ⟨a,t,ht⟩ := ih (by simpa using h)
      exact ⟨a+1,t,by simp [List.replicate_succ,ht]⟩

private theorem blockForm (w : List Bool) (h : 2 ≤ w.count false) :
    ∃ a t b, w = List.replicate a true ++ false::(t ++ false::List.replicate b true) := by
  obtain ⟨a,r,hr⟩ := firstBlue w (List.count_pos_iff.mp (by omega))
  have ha : 0 < r.count false := by
    rw [hr] at h
    simp [List.count_cons,List.count_replicate] at h
    exact List.count_pos_iff.mpr h
  obtain ⟨b,u,hu⟩ := firstBlue r.reverse (by simpa using (List.count_pos_iff.mp ha))
  have hh := congrArg List.reverse hu
  simp [List.reverse_cons,List.append_assoc] at hh
  exact ⟨a,u.reverse,b,by rw [hr,hh]⟩

def sharedRanks (a : Nat) : List Bool → List Nat
  | [] => []
  | f::t => if f then a::sharedRanks (a+1) t else sharedRanks (a+1) t
private theorem ranks_length (t : List Bool) (a : Nat) :
    (sharedRanks a t).length=t.count true := by
  induction t generalizing a with
  | nil => rfl
  | cons f t ih => cases f <;> simp [sharedRanks,ih,List.count_cons]
private theorem ranks_bound (t : List Bool) (a i : Nat) (h : i∈sharedRanks a t) :
    a≤i ∧ i<a+t.length := by
  induction t generalizing a with
  | nil => simp [sharedRanks] at h
  | cons f t ih =>
    cases f with
    | false =>
      simp [sharedRanks] at h
      have p := ih (a+1) h
      simp only [List.length_cons]; omega
    | true =>
      simp [sharedRanks] at h
      simp only [List.length_cons]
      rcases h with h|h
      · omega
      · have p := ih (a+1) h
        omega
private theorem ranks_distinct (t : List Bool) (a : Nat) : (sharedRanks a t).Nodup := by
  induction t generalizing a with
  | nil => simp [sharedRanks]
  | cons f t ih =>
    cases f <;> simp [sharedRanks,ih]
    intro H
    have p := ranks_bound t (a+1) a H
    omega
private theorem counts (w : List Bool) : w.count true + w.count false = w.length := by
  induction w with
  | nil => rfl
  | cons f w ih => cases f <;> simp [List.count_cons] <;> omega

theorem cut_word_encoding (w : List Bool) (ext : List Nat) (k : Nat) (hk : 0<k)
    (count : k+(w.count true+ext.length+1)=w.length) (slots : ∀ g∈ext,g≤w.length) :
    ∃ (d : Diagram) (t : List Bool), d.k=k ∧ d.ext=ext ∧ d.h=t.length ∧
      w=List.replicate d.a true ++ false::(t++false::List.replicate d.b true) ∧
      d.mid=sharedRanks (d.a+1) t := by
  have allc := counts w
  obtain ⟨a,t,b,H⟩ := blockForm w (by omega)
  have L : w.length=a+t.length+b+2 := by rw [H]; simp; omega
  have M : w.count true=a+b+t.count true := by
    rw [H]; simp [List.count_cons,List.count_replicate]; omega
  let d : Diagram := { a:=a,h:=t.length,b:=b,k:=k,ext:=ext,mid:=sharedRanks (a+1) t
                       kp:=hk
                       balance:=by rw [ranks_length]; omega
                       inside:=by intro i hi; have hr := ranks_bound t (a+1) i hi; omega
                       distinct:=ranks_distinct t (a+1)
                       slots:=by intro g hg; have hr := slots g hg; omega }
  exact ⟨d,t,rfl,rfl,rfl,H,rfl⟩

def E (d : Diagram) := d.a+d.h+1
def N (d : Diagram) := d.a+d.h+d.b+2
def Shared (d : Diagram) (i : Nat) := i<d.a ∨ E d<i ∨ i∈d.mid
def Blue (d : Diagram) (i : Nat) := i<N d ∧ ¬Shared d i
inductive Red | onB (i : Nat) | slot (g : Nat)
def Valid (d : Diagram) : Red → Prop
  | .onB i => i<N d ∧ Shared d i
  | .slot g => g=0 ∨ g∈d.ext
def Between (x y : Nat) : Red → Prop
  | .onB i => x<i ∧ i<y
  | .slot g => x<g ∧ g≤y
def Drop (d : Diagram) (s i : Nat) : Prop :=
  if s+d.k≤N d then s≤i ∧ i<s+d.k else s≤i ∨ i<s+d.k-N d
def Omitted (d : Diagram) (s : Nat) : Red → Prop
  | .onB i => Drop d s i
  | .slot _ => True
/- Four alternating beads: blue x,y belong to F minus I; v belongs to
   I minus F inside their arc and w belongs to I minus F outside it.
   Complement of F is the cyclic k-window starting at s. -/
def Apart (x y : Nat) : Red → Prop
  | .onB i => i<x ∨ y<i
  | .slot g => g≤x ∨ y<g
def Crossing (d : Diagram) (s : Nat) := ∃ x y v w,
  Blue d x ∧ Blue d y ∧ x<y ∧ ¬Drop d s x ∧ ¬Drop d s y ∧
  Valid d v ∧ Between x y v ∧ Omitted d s v ∧
  Valid d w ∧ Apart x y w ∧ Omitted d s w
def Compatible (d : Diagram) := ∀ s, s<N d → ¬Crossing d s
/- In the cut linear order all blues are in one I-gap precisely when
   no red lies between the first blue and the last blue. -/
def OneGap (d : Diagram) := ∀ v, Valid d v → ¬Between d.a (E d) v

private theorem endpoints (d : Diagram) : Blue d d.a ∧ Blue d (E d) := by
  have ha : d.a ∉ d.mid := fun H => (Nat.lt_irrefl _ (d.inside _ H).1)
  have he : E d ∉ d.mid := fun H => (Nat.lt_irrefl _ (d.inside _ H).2)
  unfold Blue Shared
  unfold E N at *
  constructor
  · constructor
    · omega
    · intro H; rcases H with H|H|H
      · omega
      · omega
      · exact ha H
  · constructor
    · omega
    · intro H; rcases H with H|H|H
      · omega
      · omega
      · exact he H

private theorem bounds (d : Diagram) {x : Nat} (H : Blue d x) :
    d.a≤x ∧ x≤E d := by
  obtain ⟨_,hx⟩ := H
  unfold Shared at hx
  omega

private theorem grow {x y a e : Nat} (hx : a≤x) (hy : y≤e)
    {v : Red} (H : Between x y v) : Between a e v := by
  cases v <;> simp only [Between] at * <;> omega

private theorem room (d : Diagram) {v : Red} (hv : Valid d v)
    (H : Between d.a (E d) v) : d.k≤d.h := by
  have b := d.balance
  cases v with
  | onB i =>
    obtain ⟨_,hc⟩ := hv
    unfold Shared at hc
    change d.a < i ∧ i < E d at H
    have hm : i ∈ d.mid := by
      rcases hc with hc|hc|hc
      · omega
      · omega
      · exact hc
    have hp := List.length_pos_of_mem hm
    omega
  | slot g =>
    change g=0 ∨ g∈d.ext at hv
    change d.a<g ∧ g≤E d at H
    have hm : g∈d.ext := by
      rcases hv with hv|hv
      · omega
      · exact hv
    have hp := List.length_pos_of_mem hm
    omega

private theorem interval_fit {a e i k : Nat}
    (h : a<i) (l : i<e) (sz : a+1+k≤e) (pos : 0<k) :
    ∃ s, a<s ∧ s≤i ∧ i<s+k ∧ s+k≤e := by
  by_cases h' : i < a+1+k
  · exact ⟨a+1, by omega, by omega, by omega, by omega⟩
  · exact ⟨i+1-k, by omega, by omega, by omega, by omega⟩

private theorem crossing_of_red (d : Diagram) {v : Red}
    (hv : Valid d v) (H : Between d.a (E d) v) :
    ∃ s, s<N d ∧ Crossing d s := by
  have kr := room d hv H
  have kp := d.kp
  have ep := endpoints d
  have sz : d.a+1+d.k ≤ E d := by unfold E; omega
  have sz2 : E d < N d := by unfold E N; omega
  have ea : d.a < E d := by unfold E; omega
  have make (s : Nat) (hs : d.a<s) (he : s+d.k≤E d)
      (ho : Omitted d s v) : ∃ z, z<N d ∧ Crossing d z := by
    have nr : s+d.k≤N d := by omega
    refine ⟨s, by omega, d.a, E d, v, Red.slot 0, ep.1, ep.2, ea, ?_, ?_,
      hv, H, ho, Or.inl rfl, Or.inl (Nat.zero_le _), True.intro⟩
    · simp only [Drop, if_pos nr]; omega
    · simp only [Drop, if_pos nr]; omega
  cases v with
  | onB i =>
    obtain ⟨s,hs,lo,hi,he⟩ := interval_fit H.1 H.2 sz kp
    apply make s hs he
    change Drop d s i
    simp only [Drop, if_pos (show s+d.k≤N d by omega)]
    exact ⟨lo,hi⟩
  | slot g => exact make (d.a+1) (by omega) sz True.intro

theorem single_gap (d : Diagram) : Compatible d ↔ OneGap d := by
  constructor
  · intro hc v hv H
    obtain ⟨s,hs,hx⟩ := crossing_of_red d hv H
    exact hc s hs hx
  · intro hg s _ hc
    obtain ⟨x,y,v,_,hx,hy,_,_,_,hv,hb,_⟩ := hc
    exact hg v hv (grow (bounds d hx).1 (bounds d hy).2 hb)

def below (j : Nat) : List Nat → Nat
  | [] => 0
  | i::is => (if i<j then 1 else 0) + below j is
def inv (is : List Nat) : List Nat → Nat
  | [] => 0
  | j::js => below j is + inv is js
def rightCount (cut : Nat) : List Nat → Nat
  | [] => 0
  | j::js => if j<cut then rightCount cut js else rightCount cut js+1
theorem below_low (j : Nat) (is : List Nat) (h : ∀ i∈is, j<i) :
    below j is = 0 := by
  induction is with
  | nil => rfl
  | cons i is ih =>
    have hi := h i (by simp)
    have ht := ih (fun z hz => h z (by simp [hz]))
    simp [below, show ¬i<j by omega, ht]
theorem below_high (j : Nat) (is : List Nat) (h : ∀ i∈is, i<j) :
    below j is = is.length := by
  induction is with
  | nil => rfl
  | cons i is ih =>
    have hi := h i (by simp)
    have ht := ih (fun z hz => h z (by simp [hz]))
    simp [below, hi, ht, Nat.add_comm]
theorem interior_inv (is js : List Nat) (r : Nat)
    (h : ∀ j∈js, below j is = r) : inv is js = js.length*r := by
  induction js with
  | nil => simp [inv]
  | cons j js ih =>
    have hj := h j (by simp)
    have ht := ih (fun z hz => h z (by simp [hz]))
    simp [inv,hj,ht,Nat.succ_mul,Nat.add_comm]
def Wrap (cut : Nat) (is js : List Nat) :=
  ∀ j∈js, (j<cut → ∀ i∈is, j<i) ∧ (cut≤j → ∀ i∈is, i<j)
theorem wrap_inv (cut : Nat) (is js : List Nat) (h : Wrap cut is js) :
    inv is js = rightCount cut js * is.length := by
  induction js with
  | nil => simp [inv,rightCount]
  | cons j js ih =>
    have hj := h j (by simp)
    have ht := ih (fun z hz => h z (by simp [hz]))
    by_cases hl : j<cut
    · simp [inv,rightCount, hl, below_low j is (hj.1 hl),ht]
    · simp [inv,rightCount, hl, below_high j is (hj.2 (by omega)),ht,
        Nat.succ_mul,Nat.add_mul,Nat.add_comm]
theorem wrap_parity (cut : Nat) (is js : List Nat) (h : Wrap cut is js) :
    inv is js % 2 = (rightCount cut js * is.length)%2 :=
  congrArg (fun n => n%2) (wrap_inv cut is js h)

theorem even_wrap (cut : Nat) (is js : List Nat) (h : Wrap cut is js)
    (hm : is.length%2=0) : inv is js % 2 = 0 := by
  rw [wrap_parity cut is js h,Nat.mul_mod,hm]
  simp
theorem odd_flip (m r : Nat) (hm : m%2=1) :
    ((r+1)*m)%2 ≠ (r*m)%2 := by
  rw [Nat.succ_mul,Nat.add_mod,hm]
  omega

structure Row where
  x : Int
  y : Int
  z : Int
  w : Int
def pt (t : Int) : Row := ⟨1,t,t*t,t*t*t⟩
def det3 (a b c d e f g h i : Int) := a*(e*i-f*h)-b*(d*i-f*g)+c*(d*h-e*g)
def det4 (a b c d : Row) :=
  a.x*det3 b.y b.z b.w c.y c.z c.w d.y d.z d.w
  -a.y*det3 b.x b.z b.w c.x c.z c.w d.x d.z d.w
  +a.z*det3 b.x b.y b.w c.x c.y c.w d.x d.y d.w
  -a.w*det3 b.x b.y b.z c.x c.y c.z d.x d.y d.z
def dotY (t a b c d : Int) := t*a+3*b+3*c+3*d
def Y (t : Int) : Row :=
  let f := fun (p : Row → Int) => dotY t (p (pt 1)) (p (pt 4)) (p (pt 5)) (p (pt 6))
  ⟨f Row.x,f Row.y,f Row.z,f Row.w⟩
def witness (t : Int) := det4 (Y t) (pt 2) (pt 4) (pt 5)
theorem witness_linear (t : Int) : witness t = 72*t-144 := by
  simp [witness,det4,det3,Y,dotY,pt]
  omega
theorem mutable_witness : witness 1 = -72 ∧ witness 2 = 0 ∧ witness 4 = 144 := by decide
def tetra : Diagram := ⟨2,0,0,1,[],[],by decide,by decide,by simp,by decide,by simp⟩
theorem tetra_compatible : Compatible tetra := by
  apply (single_gap tetra).2
  intro v hv h
  cases v <;> simp [Valid,Between,Shared,E,N,tetra] at * <;> omega

def ambientTriple (s : Fin 6) : List Nat :=
  [s.val%6+1,(s.val+1)%6+1,(s.val+2)%6+1]
theorem witness_not_frozen :
    ∀ s : Fin 6, ¬(([2,4,5] : List Nat).all (fun i => (ambientTriple s).contains i) = true) := by decide

end Williams73
#print axioms Williams73.cut_word_encoding
#print axioms Williams73.single_gap
#print axioms Williams73.wrap_parity
#print axioms Williams73.witness_linear
#print axioms Williams73.mutable_witness
#print axioms Williams73.tetra_compatible
