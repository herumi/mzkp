#pragma once
/*
	helpers of the C API of mzkp (internal: used only by the sources in src)
	No exception goes out of the C API: a function which may throw (std::bad_alloc etc., or an exception of a callback of the user) is called through guard or create.
*/
#include <new>

namespace mzkp { namespace capi {

// call f and return its value, or err if f throws an exception
template<class T, class Func>
T guard(T err, const Func& f)
{
	try {
		return f();
	} catch (...) {
		return err;
	}
}

// new T and f(*p). delete it and return NULL if f returns false or throws an exception
template<class T, class Func>
T *create(const Func& f)
{
	return guard<T*>(0, [&]() -> T* {
		T *p = new(std::nothrow) T();
		if (p == 0) return 0;
		bool b = false;
		try {
			b = f(*p);
		} catch (...) {
			b = false;
		}
		if (!b) {
			delete p;
			return 0;
		}
		return p;
	});
}

} } // mzkp::capi
