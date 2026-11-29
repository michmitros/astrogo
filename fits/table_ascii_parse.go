package fits

import (
	"fmt"
	"strconv"
	"strings"
)

// parseAsciiFloat parses a FITS ASCII table real number:
// [+-]digits[.digits][(E|D|e|d)[+-]digits]. If s has no decimal point the last
// dec digits of the mantissa are its fraction. It reports false for any other text
// (empty, embedded spaces, inf, nan, hexadecimal...) or an out of range value.
func parseAsciiFloat(s string, dec int) (float64, bool) {
	isDigit := func(i int) bool { return i < len(s) && s[i] >= '0' && s[i] <= '9' }

	i := 0
	sign := ""
	if i < len(s) && (s[i] == '+' || s[i] == '-') {
		sign = s[:1]
		i++
	}

	start := i
	for isDigit(i) {
		i++
	}

	intPart := s[start:i]

	frac, hasDot := "", false
	if i < len(s) && s[i] == '.' {
		hasDot = true
		i++

		fs := i
		for isDigit(i) {
			i++
		}

		frac = s[fs:i]
	}

	if intPart == "" && frac == "" {
		return 0, false
	}

	exp := ""
	if i < len(s) {
		switch s[i] {
		case 'E', 'e', 'D', 'd':
			i++
			es := i
			if i < len(s) && (s[i] == '+' || s[i] == '-') {
				i++
			}

			ds := i
			for isDigit(i) {
				i++
			}

			if ds == i {
				return 0, false
			}

			exp = s[es:i]
		}
	}

	if i != len(s) {
		return 0, false
	}

	if !hasDot && dec > 0 {
		digits := intPart
		for len(digits) <= dec {
			digits = "0" + digits
		}

		intPart, frac = digits[:len(digits)-dec], digits[len(digits)-dec:]
	}

	if intPart == "" {
		intPart = "0"
	}

	str := sign + intPart
	if frac != "" {
		str += "." + frac
	}

	if exp != "" {
		str += "e" + exp
	}

	v, err := strconv.ParseFloat(str, 64)
	if err != nil {
		return 0, false
	}

	return v, true
}

func isDigits(s string) bool {
	if s == "" {
		return false
	}

	for i := 0; i < len(s); i++ {
		if s[i] < '0' || s[i] > '9' {
			return false
		}
	}

	return true
}

// parseAsciiFormat parses Aw, Iw, Fw.d, Ew.d or Dw.d. The ".d" of F, E and D may be
// omitted (d=0); d must not exceed w.
func parseAsciiFormat(s string) (asciiFormat, error) {
	s = strings.TrimSpace(s)
	if len(s) < 2 {
		return asciiFormat{}, fmt.Errorf("invalid TFORM %q", s)
	}

	f := asciiFormat{code: s[0]}
	switch f.code {
	case 'A', 'I', 'F', 'E', 'D':
	default:
		return asciiFormat{}, fmt.Errorf("unsupported ASCII table format %q", s)
	}

	widthStr, decStr, hasDec := strings.Cut(s[1:], ".")
	if hasDec && (f.code == 'A' || f.code == 'I' || !isDigits(decStr)) {
		return asciiFormat{}, fmt.Errorf("invalid TFORM %q", s)
	}

	if !isDigits(widthStr) {
		return asciiFormat{}, fmt.Errorf("invalid TFORM %q", s)
	}

	var err error
	f.width, err = strconv.Atoi(widthStr)
	if err != nil || f.width <= 0 {
		return asciiFormat{}, fmt.Errorf("invalid TFORM %q", s)
	}

	if hasDec {
		f.dec, err = strconv.Atoi(decStr)
		if err != nil || f.dec > f.width {
			return asciiFormat{}, fmt.Errorf("invalid TFORM %q", s)
		}
	}

	return f, nil
}
