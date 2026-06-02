package gamma

import "math/cmplx"

func Gamma(z1 complex128) complex128 {
	/* Complex gamma function, Γ(z), using Lanczos approximation, published in 1964.
	Ported from Python.
	The coefficients used in the code are for when g=7 and n=9.
	*/
	const π = 3.141592653589793
	const g = 7 + 0i
	const n = 9 + 0i
	p := [...]complex128 {
    0.99999999999980993 + 0i,
    676.5203681218851 + 0i,
    -1259.1392167224028 + 0i,
    771.32342877765313 + 0i,
    -176.61502916214059 + 0i,
    12.507343278686905 + 0i,
    -0.13857109526572012 + 0i,
    9.9843695780195716e-6 + 0i,
    1.5056327351493116e-7 + 0i,
	}
	var z, y, x, t complex128
    z = complex(real(z1), imag(z1))
    if real(z) < 0.5 {
        y = π / (cmplx.Sin(π * z) * Gamma(1 - z))  // Euler reflection formula.
	} else {
        z -= 1
        x = p[0]
		for i := 1; i < 9; i++ {
            x += (p[i] / (z + complex(float64(i), 0)))
		}
        t = z + g + 0.5 + 0i
        y = cmplx.Sqrt(2 * π) * cmplx.Pow(t, (z + 0.5 + 0i)) * cmplx.Exp(-t) * x
	}
	return y
}