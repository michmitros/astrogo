package fits

import (
	"fmt"
	"math"
	"strconv"
	"strings"
)

// scaler converts raw column values to physical values: TZERO + TSCAL*raw.
// The zero value does not change values.
type scaler struct {
	active bool
	scale  float64
	zero   float64

	// exact is set if scale is 1 and zero is an integer: integer values are then
	// shifted exactly by zero, which is zeroNeg*zeroMag.
	exact   bool
	zeroNeg bool
	zeroMag uint64
}

// newScaler reads TSCALn and TZEROn of column n. Absent keywords mean 1 and 0.
// Present keywords must be finite numbers and TSCALn must not be zero.
func newScaler(h Headers, n int) (scaler, error) {
	sc := scaler{scale: 1}

	if raw, ok := h[fmt.Sprintf("TSCAL%d", n)]; ok {
		v, err := parseHeaderFloat(raw)
		if err != nil || v == 0 {
			return scaler{}, fmt.Errorf("column %d: invalid TSCAL%d %q", n, n, raw)
		}

		sc.scale = v
	}

	exactZero := true
	if raw, ok := h[fmt.Sprintf("TZERO%d", n)]; ok {
		v, err := parseHeaderFloat(raw)
		if err != nil {
			return scaler{}, fmt.Errorf("column %d: invalid TZERO%d %q", n, n, raw)
		}

		sc.zero = v
		sc.zeroNeg, sc.zeroMag, exactZero = integerMagnitude(strings.TrimSpace(raw), v)
	}

	sc.active = sc.scale != 1 || sc.zero != 0
	sc.exact = sc.scale == 1 && exactZero

	return sc, nil
}

// parseHeaderFloat parses a finite real number of a header card; the Fortran D
// exponent is accepted.
func parseHeaderFloat(raw string) (float64, error) {
	s := strings.NewReplacer("D", "E", "d", "e").Replace(strings.TrimSpace(raw))
	v, err := strconv.ParseFloat(s, 64)
	if err != nil {
		return 0, err
	}

	if math.IsInf(v, 0) || math.IsNaN(v) {
		return 0, fmt.Errorf("not finite")
	}

	return v, nil
}

// integerMagnitude reports whether the number raw (parsed as v) is an integer that fits
// in 64 bits and returns its sign and magnitude.
func integerMagnitude(raw string, v float64) (neg bool, mag uint64, ok bool) {
	if i, err := strconv.ParseInt(raw, 10, 64); err == nil {
		if i < 0 {
			return true, -uint64(i), true
		}

		return false, uint64(i), true
	}

	if u, err := strconv.ParseUint(raw, 10, 64); err == nil {
		return false, u, true
	}

	if v != math.Trunc(v) || math.Abs(v) >= 1<<64 {
		return false, 0, false
	}

	return v < 0, uint64(math.Abs(v)), true
}

// int returns the physical value of the raw integer v.
func (s scaler) int(v int64) any {
	if !s.active {
		return v
	}

	if s.exact {
		if r, ok := addInt(v, s.zeroNeg, s.zeroMag); ok {
			// With TZERO above MaxInt64 (unsigned 64-bit convention) the whole
			// column is uint64, not a mix of int64 and uint64.
			if i, isInt := r.(int64); isInt && i >= 0 && !s.zeroNeg && s.zeroMag > math.MaxInt64 {
				return uint64(i)
			}

			return r
		}
	}

	return s.scale*float64(v) + s.zero
}

// addInt returns v + (-1)^neg*mag as int64, or as uint64 if it is above MaxInt64.
// ok is false if the result is out of both ranges.
func addInt(v int64, neg bool, mag uint64) (res any, ok bool) {
	vNeg := v < 0
	vMag := uint64(v)
	if vNeg {
		vMag = -uint64(v)
	}

	var rNeg bool
	var rMag uint64
	switch {
	case vNeg == neg:
		rNeg, rMag = vNeg, vMag+mag
		if rMag < vMag {
			return nil, false
		}
	case vMag >= mag:
		rNeg, rMag = vNeg, vMag-mag
	default:
		rNeg, rMag = neg, mag-vMag
	}

	switch {
	case !rNeg && rMag <= math.MaxInt64:
		return int64(rMag), true
	case !rNeg:
		return rMag, true
	case rMag <= 1<<63:
		return int64(-rMag), true
	}

	return nil, false
}

// float returns the physical value of the raw float f.
func (s scaler) float(f float64) float64 {
	if !s.active {
		return f
	}

	return s.scale*f + s.zero
}

// complex returns the physical value of the raw complex number c.
func (s scaler) complex(c complex128) complex128 {
	if !s.active {
		return c
	}

	return complex(s.scale*real(c)+s.zero, s.scale*imag(c))
}
