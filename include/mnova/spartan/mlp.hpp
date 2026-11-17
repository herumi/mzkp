#pragma once
/**
	@file
	@brief argument for a quantized multilayer perceptron (a chain of the fully connected layers)
	@author MITSUNARI Shigeo(@herumi)
	@license modified new BSD license
	http://opensource.org/licenses/BSD-3-Clause

	The statement : output = model(input) for the committed weights and the public input and output.
	The layers are z = W x + bias, q = floor(z / 2^shift), out = relu ? max(q, 0) : q with the same `bits`.
	This is CNNArgument (spartan/cnn.hpp) for the models of the Dense layers only :
	the input is the flat vector (numIn, 1, 1), and MLPModel::addLayer is CNNModel::addDense which checks numIn.
	See spartan/cnn.hpp for the protocol (one commitment for the weights, one for the witness, one lookup and one opening).

	It is not zero-knowledge.
*/
#include <mnova/spartan/cnn.hpp>

namespace mnova {

template<class F>
struct MLPModel : CNNModel<F> {
	// numIn must be numOut of the previous layer, and bits must be the same
	bool addLayer(size_t numOut, size_t numIn, uint32_t shift, bool relu, uint32_t bits_ = 12)
	{
		if (this->layers.empty()) {
			if (!this->setInput(numIn, 1, 1, bits_)) return false;
		} else {
			if (this->cur().c != numIn || this->bits != bits_) return false;
		}
		return this->addDense(numOut, shift, relu);
	}
};

/*
	the weights as integers (W[l] is numOut x numIn of the layer l, row-major)
*/
typedef CNNWeights MLPWeights;

template<class E, class EE = IPA<typename E::Point> >
using MLPArgumentT = CNNArgumentT<E, EE>;

} // mnova
