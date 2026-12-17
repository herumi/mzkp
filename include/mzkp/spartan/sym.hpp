#pragma once
/**
	@file
	@brief symbolic field elements : the verifier of an interactive proof as a rank-1 constraint system over the messages of the prover
	@author MITSUNARI Shigeo(@herumi)
	@license modified new BSD license
	http://opensource.org/licenses/BSD-3-Clause

	Sym<F> is an affine form c + sum_i a_i x_i over the variables x_i with the coefficients in F.
	The verifier code written for a field F (the templates of sumcheck.hpp, logup.hpp, ...) runs with Sym<F> instead of F,
	where the messages of the prover are variables and the challenges are constants :
	- the sum, and the product with a constant are affine forms,
	- the product of two forms which are not constants is a new variable z with the constraint a b = z,
	- a == b records the constraint a - b = 0 and returns true (the comparison of two constants is the real one),
	- isZero() of a form which is not a constant records x inv = 1 for a new variable inv and returns false,
	- Transcript<Sym<F> >::absorb takes the next message of the prover (its variables get the next indices),
	  and squeeze gives a real challenge as a constant. They are forwarded to SymIO.
	The result is an R1CS (SymCtx::getShape) whose matrices depend on the challenges, and it is satisfied by the messages
	and the auxiliary variables (SymCtx::computeWitness) iff the verifier accepts.
	This is used to make an interactive proof zero-knowledge : the prover sends the commitments of the messages,
	and proves the R1CS by a zero-knowledge SNARK (spartan/zkcnn.hpp).

	The variables are created by Sym::deserialize (a Reader loads a proof whose field elements are placeholders of one byte,
	which Writer::skeleton writes) or by SymCtx::newVar. A variable must be absorbed exactly once.
	The products of the forms must be on the thread of SymScope (the parallel loops of the verifier are over the constants).
*/
#include <mzkp/transcript.hpp>

namespace mzkp {

template<class F> struct SymCtx;

template<class F>
struct Sym {
	typedef std::pair<uint32_t, F> Term;
	F c;
	std::vector<Term> t; // sorted by the id of the variable, the coefficients are not zero

	Sym() { c.clear(); }
	Sym(int x) : c(x) {}
	Sym(int64_t x) : c(x) {}
	Sym(const F& x) : c(x) {}
	static Sym var(uint32_t id)
	{
		Sym x;
		x.t.push_back(Term(id, F(1)));
		return x;
	}
	bool isConst() const { return t.empty(); }
	// a variable itself
	bool isVar() const { return t.size() == 1 && c.isZero() && t[0].second.isOne(); }
	void clear()
	{
		c.clear();
		t.clear();
	}
	// z = x + s y
	static void addMul(Sym& z, const Sym& x, const Sym& y, const F& s)
	{
		if (y.t.empty()) {
			F cc = x.c + y.c * s;
			if (&z != &x) z.t = x.t;
			z.c = cc;
			return;
		}
		std::vector<Term> r;
		r.reserve(x.t.size() + y.t.size());
		size_t i = 0, j = 0;
		while (i < x.t.size() || j < y.t.size()) {
			if (j == y.t.size() || (i < x.t.size() && x.t[i].first < y.t[j].first)) {
				r.push_back(x.t[i++]);
			} else if (i == x.t.size() || y.t[j].first < x.t[i].first) {
				r.push_back(Term(y.t[j].first, y.t[j].second * s));
				j++;
			} else {
				F v = x.t[i].second + y.t[j].second * s;
				if (!v.isZero()) r.push_back(Term(x.t[i].first, v));
				i++;
				j++;
			}
		}
		F cc = x.c + y.c * s;
		z.c = cc;
		z.t.swap(r);
	}
	static void add(Sym& z, const Sym& x, const Sym& y) { addMul(z, x, y, F(1)); }
	static void sub(Sym& z, const Sym& x, const Sym& y) { addMul(z, x, y, F(-1)); }
	static void neg(Sym& z, const Sym& x)
	{
		Sym zero;
		addMul(z, zero, x, F(-1));
	}
	// z = s x
	static void scale(Sym& z, const Sym& x, const F& s)
	{
		if (s.isZero()) {
			z.clear();
			return;
		}
		if (&z != &x) z.t = x.t;
		F::mul(z.c, x.c, s);
		for (size_t i = 0; i < z.t.size(); i++) z.t[i].second *= s;
	}
	static void mul(Sym& z, const Sym& x, const Sym& y)
	{
		if (y.isConst()) {
			const F s = y.c;
			scale(z, x, s);
		} else if (x.isConst()) {
			const F s = x.c;
			scale(z, y, s);
		} else {
			z = SymCtx<F>::product(x, y);
		}
	}
	Sym& operator+=(const Sym& rhs) { add(*this, *this, rhs); return *this; }
	Sym& operator-=(const Sym& rhs) { sub(*this, *this, rhs); return *this; }
	Sym& operator*=(const Sym& rhs) { mul(*this, *this, rhs); return *this; }
	friend Sym operator+(const Sym& x, const Sym& y) { Sym z; add(z, x, y); return z; }
	friend Sym operator-(const Sym& x, const Sym& y) { Sym z; sub(z, x, y); return z; }
	friend Sym operator*(const Sym& x, const Sym& y) { Sym z; mul(z, x, y); return z; }
	Sym operator-() const { Sym z; neg(z, *this); return z; }
	// the constraint this = rhs is recorded if they are not constants
	bool operator==(const Sym& rhs) const
	{
		if (isConst() && rhs.isConst()) return c == rhs.c;
		Sym d;
		sub(d, *this, rhs);
		if (d.isConst()) return d.c.isZero();
		return SymCtx<F>::assertZero(d);
	}
	bool operator!=(const Sym& rhs) const { return !(*this == rhs); }
	// the constraint this != 0 is recorded if this is not a constant
	bool isZero() const
	{
		if (isConst()) return c.isZero();
		return !SymCtx<F>::assertNonZero(*this);
	}
	// a placeholder of one byte (Writer::skeleton) becomes a new variable
	size_t deserialize(const void *buf, size_t n)
	{
		if (n < 1 || *static_cast<const uint8_t*>(buf) != 0) return 0;
		return SymCtx<F>::placeholder(*this) ? 1 : 0;
	}
};

// the size of a placeholder
template<class F>
inline size_t elemSize(const Sym<F>*) { return 1; }

/*
	the source of the challenges and the sink of the messages of the symbolic transcript
*/
template<class F>
struct SymIO {
	virtual ~SymIO() {}
	// the next message of n elements (n > 0) is absorbed. return false if there is no such message
	virtual bool absorbMessage(std::string_view label, size_t n) = 0;
	virtual void squeeze(std::string_view label, F& out) = 0;
};

template<class F>
struct SymCtx {
	typedef Sym<F> S;
	struct Con {
		S a, b, c; // a b = c
	};
	enum {
		OpMul,
		OpInv
	};
	static constexpr size_t MaxVars = size_t(1) << 22;
	/*
		index[id] of the variable id :
		>= 0 : the index of the message variable, -1 : a variable which is not absorbed yet, <= -2 : the auxiliary variable -2 - index[id]
	*/
	std::vector<int32_t> index;
	std::vector<uint32_t> msgId; // the id of the message variable
	std::vector<Con> cons;
	std::vector<std::pair<int, size_t> > auxOps; // (the operation, the index of the constraint) of the auxiliary variables
	std::vector<size_t> segSize; // the sizes of the messages
	SymIO<F> *io;
	bool ok;

	explicit SymCtx(SymIO<F> *io = 0) : io(io), ok(true) {}
	size_t numMsg() const { return msgId.size(); }
	size_t numAux() const { return auxOps.size(); }
	size_t numVars() const { return numMsg() + numAux(); }
	static SymCtx*& cur()
	{
		static thread_local SymCtx *p = 0;
		return p;
	}
	// a new variable which must be absorbed later
	bool newVar(S& x)
	{
		if (index.size() >= MaxVars) {
			ok = false;
			return false;
		}
		index.push_back(-1);
		x = S::var(uint32_t(index.size() - 1));
		return true;
	}
	static bool placeholder(S& x)
	{
		SymCtx *p = cur();
		if (p == 0) return false;
		return p->newVar(x);
	}
private:
	bool newAux(S& x, int op)
	{
		if (index.size() >= MaxVars) {
			ok = false;
			return false;
		}
		index.push_back(-2 - int32_t(auxOps.size()));
		auxOps.push_back(std::make_pair(op, cons.size()));
		x = S::var(uint32_t(index.size() - 1));
		return true;
	}
public:
	static S product(const S& a, const S& b)
	{
		SymCtx *p = cur();
		S z;
		if (p == 0) {
			assert(0);
			return z;
		}
		if (!p->newAux(z, OpMul)) {
			z.clear();
			return z;
		}
		Con con;
		con.a = a;
		con.b = b;
		con.c = z;
		p->cons.push_back(con);
		return z;
	}
	// a = 0
	static bool assertZero(const S& a)
	{
		SymCtx *p = cur();
		if (p == 0) {
			assert(0);
			return false;
		}
		Con con;
		con.a = a;
		con.b = S(1);
		p->cons.push_back(con);
		return true;
	}
	// a inv = 1
	static bool assertNonZero(const S& a)
	{
		SymCtx *p = cur();
		if (p == 0) {
			assert(0);
			return false;
		}
		S inv;
		if (!p->newAux(inv, OpInv)) return false;
		Con con;
		con.a = a;
		con.b = inv;
		con.c = S(1);
		p->cons.push_back(con);
		return true;
	}
	// the n variables are the next message
	void absorb(std::string_view label, const S *v, size_t n)
	{
		if (n == 0) return;
		for (size_t i = 0; i < n; i++) {
			if (!v[i].isVar() || index[v[i].t[0].first] != -1) {
				ok = false;
				return;
			}
		}
		for (size_t i = 0; i < n; i++) {
			const uint32_t id = v[i].t[0].first;
			index[id] = int32_t(msgId.size());
			msgId.push_back(id);
		}
		segSize.push_back(n);
		if (io == 0 || !io->absorbMessage(label, n)) ok = false;
	}
	// the variable of the message index i
	S msgVar(size_t i) const { return S::var(msgId[i]); }
	// the column of the variable id (the message variables, then the auxiliary variables). all the variables must be absorbed
	uint32_t column(uint32_t id) const
	{
		const int32_t v = index[id];
		if (v >= 0) return uint32_t(v);
		return uint32_t(numMsg() + size_t(-2 - v));
	}
	// true if all the variables were absorbed and there was no error
	bool isComplete() const
	{
		if (!ok) return false;
		for (size_t i = 0; i < index.size(); i++) {
			if (index[i] == -1) return false;
		}
		return true;
	}
private:
	void addRow(std::vector<uint32_t>& row, std::vector<uint32_t>& col, std::vector<F>& val, uint32_t r, const S& a) const
	{
		if (!a.c.isZero()) {
			row.push_back(r);
			col.push_back(uint32_t(numVars())); // u
			val.push_back(a.c);
		}
		for (size_t i = 0; i < a.t.size(); i++) {
			row.push_back(r);
			col.push_back(column(a.t[i].first));
			val.push_back(a.t[i].second);
		}
	}
	F eval(const S& a, const std::vector<F>& W) const
	{
		F s = a.c;
		for (size_t i = 0; i < a.t.size(); i++) s += a.t[i].second * W[column(a.t[i].first)];
		return s;
	}
public:
	// the R1CS of the recorded constraints : numVars() variables (the messages and the auxiliary variables), no public inputs
	bool getShape(R1CSShape<F>& shape) const
	{
		if (!isComplete() || cons.empty() || numVars() == 0) return false;
		std::vector<uint32_t> row[3], col[3];
		std::vector<F> val[3];
		for (size_t i = 0; i < cons.size(); i++) {
			addRow(row[0], col[0], val[0], uint32_t(i), cons[i].a);
			addRow(row[1], col[1], val[1], uint32_t(i), cons[i].b);
			addRow(row[2], col[2], val[2], uint32_t(i), cons[i].c);
		}
		return shape.set(uint32_t(cons.size()), uint32_t(numVars()), 0,
			row[0].data(), col[0].data(), val[0].data(), val[0].size(),
			row[1].data(), col[1].data(), val[1].data(), val[1].size(),
			row[2].data(), col[2].data(), val[2].data(), val[2].size());
	}
	/*
		W = (msg, the auxiliary variables). The auxiliary variables are computed in the order of the creation.
		return false if the sizes are wrong or a value which must not be zero is zero
	*/
	bool computeWitness(std::vector<F>& W, const std::vector<F>& msg) const
	{
		if (!isComplete() || msg.size() != numMsg()) return false;
		W.resize(numVars());
		for (size_t i = 0; i < msg.size(); i++) W[i] = msg[i];
		for (size_t j = 0; j < auxOps.size(); j++) {
			const Con& con = cons[auxOps[j].second];
			F& w = W[numMsg() + j];
			if (auxOps[j].first == OpMul) {
				w = eval(con.a, W) * eval(con.b, W);
			} else {
				const F a = eval(con.a, W);
				if (a.isZero()) return false;
				F::inv(w, a);
			}
		}
		return true;
	}
};

// set the context of the thread in the scope
template<class F>
struct SymScope {
	SymCtx<F> *prev;
	explicit SymScope(SymCtx<F>& ctx)
	{
		prev = SymCtx<F>::cur();
		SymCtx<F>::cur() = &ctx;
	}
	~SymScope() { SymCtx<F>::cur() = prev; }
	SymScope(const SymScope&) = delete;
	SymScope& operator=(const SymScope&) = delete;
};

/*
	the transcript of the symbolic verifier : the messages and the challenges are those of SymCtx::io
*/
template<class F>
class Transcript<Sym<F> > {
	typedef Sym<F> S;
	SymCtx<F>& ctx_;
public:
	explicit Transcript(SymCtx<F>& ctx) : ctx_(ctx) {}
	void absorb(std::string_view label, const S& x) { ctx_.absorb(label, &x, 1); }
	void absorb(std::string_view label, const S *v, size_t n) { ctx_.absorb(label, v, n); }
	void absorb(std::string_view label, const std::vector<S>& v) { ctx_.absorb(label, v.data(), v.size()); }
	void squeeze(std::string_view label, S& out)
	{
		F x;
		x.clear();
		if (ctx_.io) {
			ctx_.io->squeeze(label, x);
		} else {
			ctx_.ok = false;
		}
		out = S(x);
	}
	S squeeze(std::string_view label)
	{
		S x;
		squeeze(label, x);
		return x;
	}
	void squeeze(std::string_view label, S *v, size_t n)
	{
		for (size_t i = 0; i < n; i++) squeeze(label, v[i]);
	}
};

} // mzkp
