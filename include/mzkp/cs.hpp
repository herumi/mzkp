#pragma once
/**
	@file
	@brief R1CS constraint system builder (bellpepper style) and basic gadgets
	@author MITSUNARI Shigeo(@herumi)
	@license modified new BSD license
	http://opensource.org/licenses/BSD-3-Clause
*/
#include <mzkp/r1cs.hpp>
#include <vector>
#include <utility>

namespace mzkp {

/*
	a variable of the constraint system
	ONE : the constant 1
	input : public IO (allocated by the augmented circuit only)
	aux : witness
	The column index of R1CSShape is assigned by ConstraintSystem::getShape (aux k -> k, ONE -> numVars, input i -> numVars + 1 + i).
*/
struct Var {
	static constexpr uint32_t AUX_FLAG = 0x80000000u;
	uint32_t v;
	Var() : v(0) {}
	static Var one() { return Var(); }
	static Var input(uint32_t i) { Var x; x.v = i + 1; return x; }
	static Var aux(uint32_t k) { Var x; x.v = AUX_FLAG | k; return x; }
	bool isOne() const { return v == 0; }
	bool isAux() const { return (v & AUX_FLAG) != 0; }
	bool isInput() const { return !isOne() && !isAux(); }
	uint32_t index() const { return isAux() ? (v & ~AUX_FLAG) : v - 1; }
	bool operator==(const Var& rhs) const { return v == rhs.v; }
	bool operator!=(const Var& rhs) const { return v != rhs.v; }
};

/*
	a linear combination of variables with its value
	Linear operations are free in R1CS, so a Lin is the unit of the gadgets.
	The terms are sorted by Var::v (ONE, inputs, aux) so that two Lins are merged in O(n + m).
*/
template<class F>
struct Lin {
	typedef std::pair<Var, F> Term;
	std::vector<Term> terms;
	F value;
	/*
		trackTerms() = false : only the values are computed (the terms are left empty).
		The additions and the subtractions then touch only the values (no multiplication by 1 or -1).
		The terms are needed only to record the shape at setup, so the prover (ConstraintSystem with recordShape = false) skips the merging of the linear combinations.
		It is a state of the thread (a Lin does not know its ConstraintSystem) : the terms are skipped only while
		all the ConstraintSystems alive on the thread are of recordShape = false.
		Then a ConstraintSystem of recordShape = true always gets the terms, whichever others are made or destroyed meanwhile
		(the others only become slower).
	*/
	static bool trackTerms() { return trackState().track; }
	struct TrackState {
		uint32_t numRecord; // the number of the ConstraintSystems of recordShape = true
		uint32_t numValueOnly; // those of recordShape = false
		bool track;
		constexpr TrackState() : numRecord(0), numValueOnly(0), track(true) {} // constexpr: no guard of the initialization on each access
		void update() { track = numRecord > 0 || numValueOnly == 0; }
	};
	// for ConstraintSystem
	static TrackState& trackState()
	{
		static thread_local TrackState st;
		return st;
	}
	static void addSystem(bool recordShape, bool add)
	{
		TrackState& st = trackState();
		uint32_t& n = recordShape ? st.numRecord : st.numValueOnly;
		if (add) {
			n++;
		} else if (n > 0) {
			n--;
		}
		st.update();
	}
	// the position of v in terms (or where it should be inserted)
	size_t lowerBound(const Var& v) const
	{
		size_t lo = 0, hi = terms.size();
		while (lo < hi) {
			size_t mid = (lo + hi) / 2;
			if (terms[mid].first.v < v.v) {
				lo = mid + 1;
			} else {
				hi = mid;
			}
		}
		return lo;
	}

	Lin() { value.clear(); }
	explicit Lin(const F& c) { setConst(c); }
	void clear()
	{
		terms.clear();
		value.clear();
	}
	bool isConst() const
	{
		for (size_t i = 0; i < terms.size(); i++) if (!terms[i].first.isOne()) return false;
		return true;
	}
	void setConst(const F& c)
	{
		terms.clear();
		if (trackTerms() && !c.isZero()) terms.push_back(Term(Var::one(), c));
		value = c;
	}
	// add c * v (the value of v is val) : the term is merged if v already exists
	void addTerm(const Var& v, const F& c, const F& val)
	{
		if (c.isZero()) return;
		F cv;
		F::mul(cv, c, val);
		value += cv;
		if (!trackTerms()) return;
		const size_t i = lowerBound(v);
		if (i < terms.size() && terms[i].first == v) {
			terms[i].second += c;
			if (terms[i].second.isZero()) terms.erase(terms.begin() + i);
			return;
		}
		terms.insert(terms.begin() + i, Term(v, c));
	}
	Lin& operator+=(const F& c)
	{
		if (!trackTerms()) {
			value += c;
			return *this;
		}
		addTerm(Var::one(), c, F(1));
		return *this;
	}
	Lin& operator-=(const F& c)
	{
		if (!trackTerms()) {
			value -= c;
			return *this;
		}
		F mc;
		F::neg(mc, c);
		return *this += mc;
	}
	Lin& operator*=(const F& c)
	{
		if (c.isZero()) {
			clear();
			return *this;
		}
		for (size_t i = 0; i < terms.size(); i++) terms[i].second *= c;
		value *= c;
		return *this;
	}
	// this += c * x (merge of the two sorted term lists)
	void addMul(const Lin& x, const F& c)
	{
		if (c.isZero()) return;
		F cv;
		if (trackTerms() && !x.terms.empty()) {
			if (terms.empty()) {
				terms = x.terms;
				for (size_t i = 0; i < terms.size(); i++) terms[i].second *= c;
			} else {
				std::vector<Term> out;
				out.reserve(terms.size() + x.terms.size());
				size_t i = 0, j = 0;
				while (i < terms.size() || j < x.terms.size()) {
					if (j == x.terms.size() || (i < terms.size() && terms[i].first.v < x.terms[j].first.v)) {
						out.push_back(terms[i++]);
					} else if (i == terms.size() || x.terms[j].first.v < terms[i].first.v) {
						F::mul(cv, x.terms[j].second, c);
						out.push_back(Term(x.terms[j].first, cv));
						j++;
					} else {
						F::mul(cv, x.terms[j].second, c);
						cv += terms[i].second;
						if (!cv.isZero()) out.push_back(Term(terms[i].first, cv));
						i++;
						j++;
					}
				}
				terms.swap(out);
			}
		}
		F::mul(cv, x.value, c);
		value += cv;
	}
	Lin& operator+=(const Lin& x)
	{
		if (!trackTerms()) {
			value += x.value;
			return *this;
		}
		addMul(x, F(1));
		return *this;
	}
	Lin& operator-=(const Lin& x)
	{
		if (!trackTerms()) {
			value -= x.value;
			return *this;
		}
		addMul(x, F(-1));
		return *this;
	}
	friend Lin operator+(const Lin& a, const Lin& b) { Lin c(a); c += b; return c; }
	friend Lin operator-(const Lin& a, const Lin& b) { Lin c(a); c -= b; return c; }
	friend Lin operator*(const Lin& a, const F& c) { Lin d(a); d *= c; return d; }
	friend Lin operator+(const Lin& a, const F& c) { Lin d(a); d += c; return d; }
	friend Lin operator-(const Lin& a, const F& c) { Lin d(a); d -= c; return d; }
	Lin operator-() const
	{
		Lin d(*this);
		if (!trackTerms()) {
			F::neg(d.value, d.value);
			return d;
		}
		d *= F(-1);
		return d;
	}
};

/*
	constraint system
	recordShape = true : record the matrices (setup). false : compute the values only (prove).
	The values are always computed, so the same synthesize code serves both.
	A ConstraintSystem must be used and destroyed on the thread which made it.
	Several ConstraintSystems may be alive on a thread (see Lin::trackTerms).
	checkSat : check each constraint on the values. ok becomes false if a constraint does not hold (a bug of a gadget or a wrong witness).
*/
template<class F>
class ConstraintSystem {
	std::vector<F> inputs_;
	std::vector<F> aux_;
	std::vector<uint32_t> row_[3], col_[3];
	std::vector<F> val_[3];
	uint32_t numCons_;
	void addRow(int m, const Lin<F>& x)
	{
		for (size_t i = 0; i < x.terms.size(); i++) {
			row_[m].push_back(numCons_);
			col_[m].push_back(x.terms[i].first.v);
			val_[m].push_back(x.terms[i].second);
		}
	}
	uint32_t toCol(uint32_t v) const
	{
		Var x;
		x.v = v;
		if (x.isAux()) return x.index();
		if (x.isOne()) return numVars();
		return numVars() + 1 + x.index();
	}
public:
	const bool recordShape; // fixed at the constructor (see Lin::trackTerms)
	bool checkSat;
	bool ok;
	/*
		if it is set, enforce appends the values of a, b and c to rec->Az, Bz and Cz :
		they are Az, Bz and Cz of the shape of the same synthesize code (the rows are in the order of enforce)
	*/
	R1CSProducts<F> *rec;

	explicit ConstraintSystem(bool _recordShape = true)
		: numCons_(0), recordShape(_recordShape), checkSat(true), ok(true), rec(0)
	{
		Lin<F>::addSystem(recordShape, true);
	}
	~ConstraintSystem()
	{
		Lin<F>::addSystem(recordShape, false);
	}
	ConstraintSystem(const ConstraintSystem&) = delete;
	ConstraintSystem& operator=(const ConstraintSystem&) = delete;
	void clear()
	{
		inputs_.clear();
		aux_.clear();
		for (int m = 0; m < 3; m++) {
			row_[m].clear();
			col_[m].clear();
			val_[m].clear();
		}
		numCons_ = 0;
		ok = true;
	}
	uint32_t numCons() const { return numCons_; }
	uint32_t numVars() const { return (uint32_t)aux_.size(); }
	uint32_t numIO() const { return (uint32_t)inputs_.size(); }
	const std::vector<F>& getInputs() const { return inputs_; }
	const std::vector<F>& getAux() const { return aux_; }

	Var alloc(const F& v)
	{
		aux_.push_back(v);
		return Var::aux(uint32_t(aux_.size() - 1));
	}
	Var allocInput(const F& v)
	{
		inputs_.push_back(v);
		return Var::input(uint32_t(inputs_.size() - 1));
	}
	Lin<F> allocLin(const F& v)
	{
		Lin<F> x;
		const Var var = alloc(v);
		if (!Lin<F>::trackTerms()) {
			x.value = v;
			return x;
		}
		x.addTerm(var, F(1), v);
		return x;
	}
	Lin<F> allocInputLin(const F& v)
	{
		Lin<F> x;
		const Var var = allocInput(v);
		if (!Lin<F>::trackTerms()) {
			x.value = v;
			return x;
		}
		x.addTerm(var, F(1), v);
		return x;
	}
	static Lin<F> constant(const F& c) { return Lin<F>(c); }
	static Lin<F> one() { return Lin<F>(F(1)); }
	static Lin<F> zero() { return Lin<F>(); }

	// z = a b : the witnesses are mostly 0 or 1, so the multiplication is skipped for them
	static void mulValue(F& z, const F& a, const F& b)
	{
		if (a.isZero() || b.isZero()) {
			z.clear();
		} else if (a.isOne()) {
			z = b;
		} else if (b.isOne()) {
			z = a;
		} else {
			F::mul(z, a, b);
		}
	}
	// a * b = c
	void enforce(const Lin<F>& a, const Lin<F>& b, const Lin<F>& c)
	{
		if (checkSat) {
			F t;
			mulValue(t, a.value, b.value);
			if (t != c.value) ok = false;
		}
		if (rec) {
			rec->Az.push_back(a.value);
			rec->Bz.push_back(b.value);
			rec->Cz.push_back(c.value);
		}
		if (recordShape) {
			addRow(0, a);
			addRow(1, b);
			addRow(2, c);
		}
		numCons_++;
	}
	// z = a * b (allocated)
	void mul(Lin<F>& z, const Lin<F>& a, const Lin<F>& b)
	{
		F v;
		mulValue(v, a.value, b.value);
		Lin<F> t = allocLin(v); // t : z may alias a or b
		enforce(a, b, t);
		z = t;
	}
	// z = a^2
	void sqr(Lin<F>& z, const Lin<F>& a) { mul(z, a, a); }
	// a = b
	void assertEqual(const Lin<F>& a, const Lin<F>& b)
	{
		enforce(a - b, one(), zero());
	}
	void assertZero(const Lin<F>& a)
	{
		enforce(a, one(), zero());
	}
	// b in {0, 1}
	void assertBoolean(const Lin<F>& b)
	{
		enforce(b, one() - b, zero());
	}
	Lin<F> allocBit(bool b)
	{
		Lin<F> x = allocLin(F(b ? 1 : 0));
		assertBoolean(x);
		return x;
	}
	// z = cond ? a : b  (cond must be boolean) : z - b = cond * (a - b)
	void select(Lin<F>& z, const Lin<F>& cond, const Lin<F>& a, const Lin<F>& b)
	{
		Lin<F> t = allocLin(cond.value.isZero() ? b.value : a.value);
		enforce(cond, a - b, t - b);
		z = t;
	}
	// e = (a == b) ? 1 : 0 : (a - b) * w = 1 - e, (a - b) * e = 0
	void isEqual(Lin<F>& e, const Lin<F>& a, const Lin<F>& b)
	{
		Lin<F> d = a - b;
		bool eq = d.value.isZero();
		F w;
		if (eq) {
			w.clear();
		} else {
			F::inv(w, d.value);
		}
		Lin<F> el = allocLin(F(eq ? 1 : 0));
		Lin<F> wl = allocLin(w);
		enforce(d, wl, one() - el);
		enforce(d, el, zero());
		e = el;
	}
	void isZero(Lin<F>& e, const Lin<F>& a)
	{
		isEqual(e, a, zero());
	}
	// e = a AND b (both boolean) : e = a * b
	void andBit(Lin<F>& e, const Lin<F>& a, const Lin<F>& b) { mul(e, a, b); }
	// e = a OR b : e = a + b - a b
	void orBit(Lin<F>& e, const Lin<F>& a, const Lin<F>& b)
	{
		Lin<F> ab;
		mul(ab, a, b);
		e = a + b - ab;
	}
	static Lin<F> notBit(const Lin<F>& a) { return one() - a; }
	/*
		z = num / den : z * den = num
		If den = 0 then z = 0 and the constraint requires num = 0 (used for the incomplete point addition).
	*/
	void div(Lin<F>& z, const Lin<F>& num, const Lin<F>& den)
	{
		F v;
		if (den.value.isZero()) {
			v.clear();
		} else {
			F::inv(v, den.value);
			v *= num.value;
		}
		Lin<F> t = allocLin(v);
		enforce(t, den, num);
		z = t;
	}
	// y = 1 / x (x must be nonzero)
	void inv(Lin<F>& y, const Lin<F>& x) { div(y, one(), x); }
	/*
		bits[i] = the i-th bit of x for i < n (little endian), sum_{i<n} 2^i bits[i] = x
		The value of x must be less than 2^n (ok = false otherwise).
		n + 1 constraints
	*/
	void toBits(std::vector<Lin<F> >& bits, const Lin<F>& x, size_t n)
	{
		uint8_t buf[FIELD_BYTE];
		memset(buf, 0, sizeof(buf));
		x.value.getLittleEndian(buf, sizeof(buf));
		bits.resize(n);
		Lin<F> sum;
		F pw = 1;
		for (size_t i = 0; i < n; i++) {
			bool b = (buf[i / 8] >> (i % 8)) & 1;
			bits[i] = allocBit(b);
			sum.addMul(bits[i], pw);
			pw += pw;
		}
		enforce(sum, one(), x);
	}
	/*
		strict bit decomposition : bits (bitSize of F) and the value represented by the bits is less than the modulus of F
		(the decomposition is canonical : a malicious prover cannot use x + p)
	*/
	void toBitsStrict(std::vector<Lin<F> >& bits, const Lin<F>& x)
	{
		const size_t n = F::getBitSize();
		toBits(bits, x, n);
		assertLessThanModulus(bits);
	}
	/*
		assert that the integer sum_i 2^i bits[i] is less than the modulus p of F
		Compare with m = p - 1 from the MSB : eq = "the prefix equals that of m".
		m_i = 1 : eq_new = eq AND bits[i] (if bits[i] = 0 the value is less)
		m_i = 0 : eq AND bits[i] = 0 (bits[i] must be 0 while the prefix is equal)
	*/
	void assertLessThanModulus(const std::vector<Lin<F> >& bits)
	{
		const size_t n = F::getBitSize();
		assert(bits.size() == n);
		F m = -1; // p - 1
		uint8_t buf[FIELD_BYTE];
		memset(buf, 0, sizeof(buf));
		m.getLittleEndian(buf, sizeof(buf));
		Lin<F> eq = one();
		for (size_t i = n; i > 0; ) {
			i--;
			bool mi = (buf[i / 8] >> (i % 8)) & 1;
			if (mi) {
				Lin<F> t;
				mul(t, eq, bits[i]);
				eq = t;
			} else {
				enforce(eq, bits[i], zero());
			}
		}
	}
	// x = sum_{i<n} 2^i bits[i] (free)
	static void fromBits(Lin<F>& x, const Lin<F> *bits, size_t n)
	{
		x.clear();
		F pw = 1;
		for (size_t i = 0; i < n; i++) {
			x.addMul(bits[i], pw);
			pw += pw;
		}
	}
	// x is in [0, 2^n) : n + 1 constraints
	void assertRange(const Lin<F>& x, size_t n)
	{
		std::vector<Lin<F> > bits;
		toBits(bits, x, n);
	}

	// the shape (requires recordShape)
	bool getShape(R1CSShape<F>& S) const
	{
		if (!recordShape) return false;
		std::vector<uint32_t> col[3];
		for (int m = 0; m < 3; m++) {
			col[m].resize(col_[m].size());
			for (size_t i = 0; i < col[m].size(); i++) col[m][i] = toCol(col_[m][i]);
		}
		return S.set(numCons_, numVars(), numIO(),
			row_[0].data(), col[0].data(), val_[0].data(), val_[0].size(),
			row_[1].data(), col[1].data(), val_[1].data(), val_[1].size(),
			row_[2].data(), col[2].data(), val_[2].data(), val_[2].size());
	}
	// W = aux, X = inputs
	void getWitness(std::vector<F>& W, std::vector<F>& X) const
	{
		local::poolCopy(W, aux_);
		X = inputs_;
	}
};

} // mzkp
