package fits

import (
	"cmp"
	"encoding/binary"
	"maps"
	"math"
	"reflect"
	"slices"
	"strconv"
	"strings"
	"testing"
)

func TestToTable(t *testing.T) {
	tests := map[string]struct {
		hdu      HDU
		wantRows int
		wantCols map[string][]any
	}{
		"string column with trailing spaces trimmed": {
			hdu: asciiTableHDU(8, 2, []asciiCol{
				{form: "A5", bcol: 1, values: []string{"ab   ", "  cd "}},
				{form: "I3", bcol: 6, values: []string{" 42", "-7 "}},
			}, Headers{"TTYPE1": "NAME", "TTYPE2": "VAL"}),
			wantRows: 2,
			wantCols: map[string][]any{
				"NAME": {"ab", "  cd"},
				"VAL":  {int64(42), int64(-7)},
			},
		},
		"int column with TNULL, blank and invalid fields": {
			hdu: asciiTableHDU(5, 5, []asciiCol{
				{form: "I5", bcol: 1, values: []string{
					"  42 ", "     ", "  -7 ", "  99 ", "  1x ",
				}},
			}, Headers{"TTYPE1": "VAL", "TNULL1": "99"}),
			wantRows: 5,
			wantCols: map[string][]any{
				"VAL": {int64(42), nil, int64(-7), nil, nil},
			},
		},
		"float columns with blank, invalid and D exponent": {
			hdu: asciiTableHDU(20, 3, []asciiCol{
				{form: "E8", bcol: 1, values: []string{" 1.5E+03", "        ", "  -2E+00"}},
				{form: "D8", bcol: 9, values: []string{" 2.5D-01", " 1.0D+00", "   nope "}},
				{form: "F4", bcol: 17, values: []string{"-1.0", "  3.", "abc "}},
			}, Headers{"TTYPE1": "EXP", "TTYPE2": "DBL", "TTYPE3": "F"}),
			wantRows: 3,
			wantCols: map[string][]any{
				"EXP": {1500.0, math.NaN(), -2.0},
				"DBL": {0.25, 1.0, math.NaN()},
				"F":   {-1.0, 3.0, math.NaN()},
			},
		},
		"TSCAL and TZERO are applied": {
			hdu: asciiTableHDU(4, 1, []asciiCol{
				{form: "I4", bcol: 1, values: []string{"  12"}},
			}, Headers{"TTYPE1": "VAL", "TSCAL1": "2", "TZERO1": "10"}),
			wantRows: 1,
			wantCols: map[string][]any{
				"VAL": {34.0},
			},
		},
		"integer TZERO keeps integers and null is not scaled": {
			hdu: asciiTableHDU(4, 2, []asciiCol{
				{form: "I4", bcol: 1, values: []string{"  12", "  -1"}},
			}, Headers{"TTYPE1": "VAL", "TZERO1": "100", "TNULL1": "-1"}),
			wantRows: 2,
			wantCols: map[string][]any{
				"VAL": {int64(112), nil},
			},
		},
		"float scaling": {
			hdu: asciiTableHDU(6, 1, []asciiCol{
				{form: "F6.1", bcol: 1, values: []string{"  1.5 "}},
			}, Headers{"TTYPE1": "F", "TSCAL1": "2", "TZERO1": "1"}),
			wantRows: 1,
			wantCols: map[string][]any{"F": {4.0}},
		},
		"implied decimal point": {
			hdu: asciiTableHDU(14, 2, []asciiCol{
				{form: "F5.2", bcol: 1, values: []string{"12345", "   -5"}},
				{form: "E9.2", bcol: 6, values: []string{"  12345E1", "  1.5E+1"}},
			}, Headers{"TTYPE1": "F", "TTYPE2": "E"}),
			wantRows: 2,
			wantCols: map[string][]any{
				"F": {123.45, -0.05},
				"E": {1234.5, 15.0},
			},
		},
		"non FITS floats are NaN": {
			hdu: asciiTableHDU(4, 5, []asciiCol{
				{form: "F4.1", bcol: 1, values: []string{"inf ", "nan ", "0x1p", "1 .5", " 1E "}},
			}, Headers{"TTYPE1": "F"}),
			wantRows: 5,
			wantCols: map[string][]any{
				"F": {math.NaN(), math.NaN(), math.NaN(), math.NaN(), math.NaN()},
			},
		},
		"text TNULL for float, integer and string": {
			hdu: asciiTableHDU(14, 2, []asciiCol{
				{form: "F6.1", bcol: 1, values: []string{"-999.0", "   1.5"}},
				{form: "I4", bcol: 7, values: []string{"----", "   3"}},
				{form: "A4", bcol: 11, values: []string{"none", "abcd"}},
			}, Headers{
				"TTYPE1": "F", "TTYPE2": "I", "TTYPE3": "S",
				"TNULL1": "-999.0", "TNULL2": "----", "TNULL3": "none",
			}),
			wantRows: 2,
			wantCols: map[string][]any{
				"F": {math.NaN(), 1.5},
				"I": {nil, int64(3)},
				"S": {nil, "abcd"},
			},
		},
		"missing or blank TTYPE falls back to COLn": {
			hdu: asciiTableHDU(6, 1, []asciiCol{
				{form: "I3", bcol: 1, values: []string{"  1"}},
				{form: "I3", bcol: 4, values: []string{"  2"}},
			}, Headers{"TTYPE1": "ID", "TTYPE2": "  "}),
			wantRows: 1,
			wantCols: map[string][]any{
				"ID":   {int64(1)},
				"COL2": {int64(2)},
			},
		},
		"zero rows": {
			hdu: asciiTableHDU(
				4,
				0,
				[]asciiCol{{form: "I4", bcol: 1}}, Headers{"TTYPE1": "VAL"},
			),
			wantRows: 0,
			wantCols: map[string][]any{
				"VAL": {},
			},
		},
		"no columns": {
			hdu:      asciiTableHDU(4, 2, nil, nil),
			wantRows: 2,
			wantCols: map[string][]any{},
		},
	}

	for name, tt := range tests {
		t.Run(name, func(t *testing.T) {
			tbl, err := ToTable(tt.hdu)
			if err != nil {
				t.Fatalf("ToTable() error=%v", err)
			}

			if tbl.RowCount != tt.wantRows {
				t.Errorf("RowCount=%d want %d", tbl.RowCount, tt.wantRows)
			}

			if len(tbl.Data) != len(tt.wantCols) {
				t.Errorf("columns=%d want %d", len(tbl.Data), len(tt.wantCols))
			}

			for col, want := range tt.wantCols {
				wantAnyColumn(t, tbl, col, want)
			}
		})
	}
}

func TestToBinTable(t *testing.T) {
	tests := map[string]struct {
		hdu      HDU
		wantRows int
		wantCols map[string][]any
	}{
		"unsigned byte and int16 with TNULL": {
			hdu: binTableHDU(3, []binCol{
				{form: "B", width: 1, cells: [][]byte{
					{1}, {255}, {7},
				}},
				{form: "I", width: 2, cells: [][]byte{
					{0xFF, 0xFE}, {0, 5}, {0x80, 0},
				}},
			}, nil, Headers{"TTYPE1": "B", "TTYPE2": "I", "TNULL1": "255"}),
			wantRows: 3,
			wantCols: map[string][]any{
				"B": {int64(1), nil, int64(7)},
				"I": {int64(-2), int64(5), int64(-32768)},
			},
		},
		"int32 and int64 with TNULL": {
			hdu: binTableHDU(2, []binCol{
				{form: "J", width: 4, cells: [][]byte{
					{0, 0, 0, 1},
					{0xFF, 0xFF, 0xFF, 0xFF},
				}},
				{form: "K", width: 8, cells: [][]byte{
					{0, 0, 0, 0, 0, 0, 0, 5},
					{0xFF, 0xFF, 0xFF, 0xFF, 0xFF, 0xFF, 0xFF, 0xFF},
				}},
			}, nil, Headers{"TTYPE1": "J", "TTYPE2": "K", "TNULL1": "-1"}),
			wantRows: 2,
			wantCols: map[string][]any{
				"J": {int64(1), nil},
				"K": {int64(5), int64(-1)},
			},
		},
		"float columns keep NaN": {
			hdu: binTableHDU(2, []binCol{
				{form: "E", width: 4, cells: [][]byte{
					bits32(1.5),
					bits32(float32(math.NaN())),
				}},
				{form: "D", width: 8, cells: [][]byte{bits64(-2.25), bits64(math.NaN())}},
			}, nil, Headers{"TTYPE1": "E", "TTYPE2": "D"}),
			wantRows: 2,
			wantCols: map[string][]any{
				"E": {float64(1.5), math.NaN()},
				"D": {-2.25, math.NaN()},
			},
		},
		"complex columns": {
			hdu: binTableHDU(1, []binCol{
				{form: "C", width: 8, cells: [][]byte{append(bits32(1), bits32(-2)...)}},
				{form: "M", width: 16, cells: [][]byte{append(bits64(3), bits64(4)...)}},
			}, nil, Headers{"TTYPE1": "C", "TTYPE2": "M"}),
			wantRows: 1,
			wantCols: map[string][]any{
				"C": {complex(1.0, -2.0)},
				"M": {complex(3.0, 4.0)},
			},
		},
		"logical columns with and without repeat count": {
			hdu: binTableHDU(3, []binCol{
				{form: "L", width: 1, cells: [][]byte{{'T'}, {'F'}, {0}}},
				{form: "2L", width: 2, cells: [][]byte{{'T', 'F'}, {0, 'T'}, {'F', 'F'}}},
			}, nil, Headers{"TTYPE1": "L", "TTYPE2": "LA"}),
			wantRows: 3,
			wantCols: map[string][]any{
				"L":  {true, false, nil},
				"LA": {[]any{true, false}, []any{nil, true}, []any{false, false}},
			},
		},
		"character column with trailing spaces trimmed": {
			hdu: binTableHDU(2, []binCol{
				{form: "5A", width: 5, cells: [][]byte{[]byte("ab   "), []byte("  cd ")}},
			}, nil, Headers{"TTYPE1": "NAME"}),
			wantRows: 2,
			wantCols: map[string][]any{
				"NAME": {"ab", "  cd"},
			},
		},
		"bit column": {
			hdu: binTableHDU(1, []binCol{
				{form: "12X", width: 2, cells: [][]byte{{0xA0, 0x0F}}},
			}, nil, Headers{"TTYPE1": "FLAGS"}),
			wantRows: 1,
			wantCols: map[string][]any{
				"FLAGS": {BitArray{BitCount: 12, Bytes: []byte{0xA0, 0x0F}}},
			},
		},
		"repeated integer column with TDIM and TNULL": {
			hdu: binTableHDU(2, []binCol{
				{form: "2J", width: 8, cells: [][]byte{
					{0, 0, 0, 1, 0, 0, 0, 2},
					{0, 0, 0, 3, 0, 0, 0, 9},
				}},
			},
				nil, Headers{"TTYPE1": "PAIR", "TDIM1": "(2)", "TNULL1": "9"},
			),
			wantRows: 2,
			wantCols: map[string][]any{
				"PAIR": {[]any{int64(1), int64(2)}, []any{int64(3), nil}},
			},
		},
		"heap column with P descriptors": {
			hdu: binTableHDU(2, []binCol{
				{form: "1PI(2)", width: 8, cells: [][]byte{
					{0, 0, 0, 2, 0, 0, 0, 0},
					{0, 0, 0, 1, 0, 0, 0, 4},
				}},
			},
				[]byte{0, 1, 0xFF, 0xFF, 0, 7},
				Headers{"TTYPE1": "VAR"},
			),
			wantRows: 2,
			wantCols: map[string][]any{
				"VAR": {[]any{int64(1), int64(-1)}, []any{int64(7)}},
			},
		},
		"heap integer elements with TNULL": {
			hdu: binTableHDU(
				1, []binCol{
					{form: "1PJ", width: 8, cells: [][]byte{{0, 0, 0, 2, 0, 0, 0, 0}}},
				},
				[]byte{0, 0, 0, 1, 0xFF, 0xFF, 0xFF, 0xFF},
				Headers{"TTYPE1": "VAR", "TNULL1": "-1"},
			),
			wantRows: 1,
			wantCols: map[string][]any{
				"VAR": {[]any{int64(1), nil}},
			},
		},
		"heap column with Q descriptors": {
			hdu: binTableHDU(1,
				[]binCol{
					{form: "1QD", width: 16, cells: [][]byte{{0, 0, 0, 0, 0, 0, 0, 1, 0, 0, 0, 0, 0, 0, 0, 0}}},
				},
				bits64(0.25),
				Headers{"TTYPE1": "VAR"},
			),
			wantRows: 1,
			wantCols: map[string][]any{
				"VAR": {[]any{0.25}},
			},
		},
		"THEAP leaves a gap before the heap": {
			hdu: binTableHDU(1, []binCol{
				{form: "1PJ", width: 8, cells: [][]byte{{0, 0, 0, 1, 0, 0, 0, 0}}},
			}, append(make([]byte, 4), 0, 0, 0, 9), Headers{"TTYPE1": "VAR", "THEAP": "12"}),
			wantRows: 1,
			wantCols: map[string][]any{
				"VAR": {[]any{int64(9)}},
			},
		},
		"unsigned integer convention": {
			hdu: binTableHDU(2, []binCol{
				{form: "I", width: 2, cells: [][]byte{{0x80, 0}, {0x7F, 0xFF}}},
				{form: "K", width: 8, cells: [][]byte{
					{0x80, 0, 0, 0, 0, 0, 0, 0}, {0x7F, 0xFF, 0xFF, 0xFF, 0xFF, 0xFF, 0xFF, 0xFF},
				}},
				{form: "B", width: 1, cells: [][]byte{{0}, {255}}},
			}, nil, Headers{
				"TTYPE1": "U16", "TZERO1": "32768",
				"TTYPE2": "U64", "TZERO2": "9223372036854775808",
				"TTYPE3": "S8", "TZERO3": "-128",
			}),
			wantRows: 2,
			wantCols: map[string][]any{
				"U16": {int64(0), int64(65535)},
				"U64": {uint64(0), uint64(math.MaxUint64)},
				"S8":  {int64(-128), int64(127)},
			},
		},
		"TSCAL and TZERO on floats, ints, complex and heap": {
			hdu: binTableHDU(1, []binCol{
				{form: "J", width: 4, cells: [][]byte{{0, 0, 0, 10}}},
				{form: "E", width: 4, cells: [][]byte{bits32(1.5)}},
				{form: "C", width: 8, cells: [][]byte{append(bits32(1), bits32(2)...)}},
				{form: "1PI", width: 8, cells: [][]byte{{0, 0, 0, 2, 0, 0, 0, 0}}},
				{form: "A", width: 1, cells: [][]byte{{'x'}}},
			}, []byte{0, 1, 0, 2}, Headers{
				"TTYPE1": "J", "TSCAL1": "0.5", "TZERO1": "1",
				"TTYPE2": "E", "TSCAL2": "2",
				"TTYPE3": "C", "TSCAL3": "2", "TZERO3": "1",
				"TTYPE4": "P", "TZERO4": "10",
				"TTYPE5": "A", "TSCAL5": "oops",
			}),
			wantRows: 1,
			wantCols: map[string][]any{
				"J": {6.0},
				"E": {3.0},
				"C": {complex(3.0, 4.0)},
				"P": {[]any{int64(11), int64(12)}},
				"A": {"x"},
			},
		},
		"TNULL is compared on raw values": {
			hdu: binTableHDU(2, []binCol{
				{form: "J", width: 4, cells: [][]byte{{0, 0, 0, 5}, {0, 0, 0, 6}}},
			}, nil, Headers{"TTYPE1": "J", "TNULL1": "5", "TZERO1": "5"}),
			wantRows: 2,
			wantCols: map[string][]any{"J": {nil, int64(11)}},
		},
		"invalid TNULL is ignored for float columns": {
			hdu: binTableHDU(1, []binCol{
				{form: "E", width: 4, cells: [][]byte{bits32(1)}},
			}, nil, Headers{"TTYPE1": "E", "TNULL1": "abc"}),
			wantRows: 1,
			wantCols: map[string][]any{"E": {1.0}},
		},
		"strings stop at NUL": {
			hdu: binTableHDU(1, []binCol{
				{form: "6A", width: 6, cells: [][]byte{{'a', 'b', 0, 'x', 'y', ' '}}},
			}, nil, Headers{"TTYPE1": "S"}),
			wantRows: 1,
			wantCols: map[string][]any{"S": {"ab"}},
		},
		"array of strings rAw": {
			hdu: binTableHDU(1, []binCol{
				{form: "6A3", width: 6, cells: [][]byte{[]byte("ab cde")}},
			}, nil, Headers{"TTYPE1": "S", "TDIM1": "(3,2)"}),
			wantRows: 1,
			wantCols: map[string][]any{"S": {[]any{"ab", "cde"}}},
		},
		"zero repeat count": {
			hdu: binTableHDU(2, []binCol{
				{form: "0J", width: 0},
				{form: "1J", width: 4, cells: [][]byte{{0, 0, 0, 1}, {0, 0, 0, 2}}},
				{form: "0A", width: 0},
				{form: "0X", width: 0},
				{form: "0PJ", width: 0},
			}, nil, Headers{
				"TTYPE1": "Z", "TTYPE2": "V", "TTYPE3": "S", "TTYPE4": "B", "TTYPE5": "P",
			}),
			wantRows: 2,
			wantCols: map[string][]any{
				"Z": {[]any{}, []any{}},
				"V": {int64(1), int64(2)},
				"S": {"", ""},
				"B": {BitArray{Bytes: []byte{}}, BitArray{Bytes: []byte{}}},
				"P": {[]any{}, []any{}},
			},
		},
		"heap strings, bits and complex": {
			hdu: binTableHDU(2, []binCol{
				{form: "1PA", width: 8, cells: [][]byte{
					{0, 0, 0, 3, 0, 0, 0, 0}, {0, 0, 0, 0, 0, 0, 0, 3},
				}},
				{form: "1PX", width: 8, cells: [][]byte{
					{0, 0, 0, 10, 0, 0, 0, 3}, {0, 0, 0, 0, 0, 0, 0, 0},
				}},
				{form: "1PC", width: 8, cells: [][]byte{
					{0, 0, 0, 1, 0, 0, 0, 5}, {0, 0, 0, 0, 0, 0, 0, 0},
				}},
			}, append(append([]byte("ab "), 0xA0, 0xC0), append(bits32(1), bits32(-1)...)...),
				Headers{"TTYPE1": "S", "TTYPE2": "X", "TTYPE3": "C"}),
			wantRows: 2,
			wantCols: map[string][]any{
				"S": {"ab", ""},
				"X": {BitArray{BitCount: 10, Bytes: []byte{0xA0, 0xC0}}, BitArray{Bytes: []byte{}}},
				"C": {[]any{complex(1.0, -1.0)}, []any{}},
			},
		},
		"unused invalid THEAP is ignored": {
			hdu: binTableHDU(1, []binCol{
				{form: "1J", width: 4, cells: [][]byte{{0, 0, 0, 1}}},
			}, nil, Headers{"TTYPE1": "V", "THEAP": "x"}),
			wantRows: 1,
			wantCols: map[string][]any{"V": {int64(1)}},
		},
		"zero rows": {
			hdu:      binTableHDU(0, []binCol{{form: "1J", width: 4}}, nil, Headers{"TTYPE1": "VAL"}),
			wantRows: 0,
			wantCols: map[string][]any{
				"VAL": {},
			},
		},
	}

	for name, tt := range tests {
		t.Run(name, func(t *testing.T) {
			tbl, err := ToTable(tt.hdu)
			if err != nil {
				t.Fatalf("ToTable() error=%v", err)
			}

			if tbl.Type != ExtBinTable {
				t.Errorf("Type=%q want %q", tbl.Type, ExtBinTable)
			}

			if tbl.RowCount != tt.wantRows {
				t.Errorf("RowCount=%d want %d", tbl.RowCount, tt.wantRows)
			}

			if len(tbl.Data) != len(tt.wantCols) {
				t.Errorf("columns=%d want %d", len(tbl.Data), len(tt.wantCols))
			}

			for col, want := range tt.wantCols {
				wantAnyColumn(t, tbl, col, want)
			}
		})
	}
}

func TestToBinTableErrors(t *testing.T) {
	base := func() HDU {
		return binTableHDU(2, []binCol{
			{form: "1J", width: 4, cells: [][]byte{{0, 0, 0, 1}, {0, 0, 0, 2}}},
			{form: "1D", width: 8, cells: [][]byte{bits64(1), bits64(2)}},
		}, nil, Headers{"TTYPE1": "A", "TTYPE2": "B"})
	}

	// heapBase has a variable-length column, so THEAP is validated.
	heapBase := func() HDU {
		return binTableHDU(1, []binCol{
			{form: "1PJ", width: 8, cells: [][]byte{{0, 0, 0, 1, 0, 0, 0, 0}}},
		}, []byte{0, 0, 0, 1}, Headers{"TTYPE1": "A"})
	}

	tests := map[string]func() HDU{
		"NAXIS is not 2": func() HDU {
			return withHeaders(base(), Headers{"NAXIS": "1"})
		},
		"BITPIX is not 8": func() HDU {
			return withHeaders(base(), Headers{"BITPIX": "16"})
		},
		"negative PCOUNT": func() HDU {
			return withHeaders(base(), Headers{"PCOUNT": "-1"})
		},
		"heap too short": func() HDU {
			return withHeaders(base(), Headers{"PCOUNT": "8"})
		},
		"THEAP is not a number": func() HDU {
			return withHeaders(heapBase(), Headers{"THEAP": "x"})
		},
		"THEAP inside the table rows": func() HDU {
			return withHeaders(heapBase(), Headers{"THEAP": "4"})
		},
		"THEAP after the heap end": func() HDU {
			return withHeaders(heapBase(), Headers{"THEAP": "100"})
		},
		"GCOUNT is not 1": func() HDU {
			return withHeaders(base(), Headers{"GCOUNT": "2"})
		},
		"invalid PCOUNT text": func() HDU {
			return withHeaders(base(), Headers{"PCOUNT": "x"})
		},
		"duplicate column name ignoring case": func() HDU {
			return withHeaders(base(), Headers{"TTYPE1": "Flux", "TTYPE2": "FLUX"})
		},
		"TSCAL is zero": func() HDU {
			return withHeaders(base(), Headers{"TSCAL1": "0"})
		},
		"invalid TZERO": func() HDU {
			return withHeaders(base(), Headers{"TZERO2": "abc"})
		},
		"too many fields": func() HDU {
			return withHeaders(base(), Headers{"TFIELDS": "1000"})
		},
		"NAXIS1 times NAXIS2 overflows": func() HDU {
			return withHeaders(base(), Headers{
				"NAXIS1": "4611686018427387904", "NAXIS2": "4",
			})
		},
		"invalid maxelem suffix": func() HDU {
			return withHeaders(base(), Headers{"TFORM2": "1PJ(abc)"})
		},
		"string length greater than repeat count": func() HDU {
			return withHeaders(base(), Headers{"TFORM1": "2A3"})
		},
		"missing TFORM": func() HDU {
			return withoutHeaders(base(), "TFORM2")
		},
		"unsupported format": func() HDU {
			return withHeaders(base(), Headers{"TFORM1": "1Z"})
		},
		"variable-length column with repeat count": func() HDU {
			return withHeaders(base(), Headers{"TFORM2": "2PJ(4)"})
		},
		"unsupported heap element type": func() HDU {
			return withHeaders(base(), Headers{"TFORM2": "1PZ(4)"})
		},
		"column exceeds row width": func() HDU {
			return withHeaders(base(), Headers{"TFORM2": "2D"})
		},
		"repeat count exceeds row width": func() HDU {
			return withHeaders(base(), Headers{"TFORM1": "100J"})
		},
		"invalid TNULL": func() HDU {
			return withHeaders(base(), Headers{"TNULL1": "abc"})
		},
		"TDIM does not match repeat count": func() HDU {
			return withHeaders(base(), Headers{"TDIM1": "(3)"})
		},
		"TDIM without parentheses": func() HDU {
			return withHeaders(base(), Headers{"TDIM1": "1"})
		},
		"TDIM with zero dimension": func() HDU {
			return withHeaders(base(), Headers{"TDIM1": "(0)"})
		},
		"heap descriptor count exceeds heap": func() HDU {
			return binTableHDU(1, []binCol{
				{form: "1PJ", width: 8, cells: [][]byte{{0, 0, 0, 3, 0, 0, 0, 0}}},
			}, []byte{0, 0, 0, 1}, nil)
		},
		"heap descriptor offset exceeds heap": func() HDU {
			return binTableHDU(1, []binCol{
				{form: "1PJ", width: 8, cells: [][]byte{{0, 0, 0, 1, 0, 0, 0, 5}}},
			}, []byte{0, 0, 0, 1}, nil)
		},
		"negative heap descriptor count": func() HDU {
			return binTableHDU(1, []binCol{
				{form: "1PJ", width: 8, cells: [][]byte{{0xFF, 0xFF, 0xFF, 0xFF, 0, 0, 0, 0}}},
			}, []byte{0, 0, 0, 1}, nil)
		},
	}

	for name, build := range tests {
		t.Run(name, func(t *testing.T) {
			tbl, err := ToTable(build())
			if err == nil {
				t.Errorf("ToTable() error=nil, want error")
			}

			if tbl != nil {
				t.Errorf("ToTable() table=%v, want nil", tbl)
			}
		})
	}
}

func TestToTableMeta(t *testing.T) {
	hdu := asciiTableHDU(4, 2, []asciiCol{
		{form: "I4", bcol: 1, values: []string{"  1", "  2"}},
	}, Headers{"TTYPE1": "VAL", "EXTNAME": "OBS"})

	tbl, err := ToTable(hdu)
	if err != nil {
		t.Fatalf("ToTable() error=%v", err)
	}

	if tbl.Type != ExtTable {
		t.Errorf("Type=%q want %q", tbl.Type, ExtTable)
	}

	if tbl.ExtName != "OBS" {
		t.Errorf("ExtName=%q want %q", tbl.ExtName, "OBS")
	}

	if tbl.RowCount != 2 {
		t.Errorf("RowCount=%d want 2", tbl.RowCount)
	}

	if !maps.Equal(tbl.Headers, hdu.Headers) {
		t.Errorf("Headers=%v want %v", tbl.Headers, hdu.Headers)
	}

	hdu.Headers["EXTNAME"] = "CHANGED"
	if tbl.Headers["EXTNAME"] != "OBS" {
		t.Errorf("Headers share memory with the HDU")
	}

	if !slices.Equal(tbl.Columns, []string{"VAL"}) {
		t.Errorf("Columns=%v want [VAL]", tbl.Columns)
	}
}

func TestToTableErrors(t *testing.T) {
	base := func() HDU {
		return asciiTableHDU(6, 2, []asciiCol{
			{form: "I3", bcol: 1, values: []string{"  1", "  2"}},
			{form: "A3", bcol: 4, values: []string{"abc", "def"}},
		}, Headers{"TTYPE1": "A", "TTYPE2": "B"})
	}

	tests := map[string]func() HDU{
		"not a table extension": func() HDU {
			return withHeaders(base(), Headers{"XTENSION": "IMAGE"})
		},
		"NAXIS is not 2": func() HDU {
			return withHeaders(base(), Headers{"NAXIS": "1"})
		},
		"BITPIX is not 8": func() HDU {
			return withHeaders(base(), Headers{"BITPIX": "16"})
		},
		"PCOUNT is not zero": func() HDU {
			return withHeaders(base(), Headers{"PCOUNT": "4"})
		},
		"invalid NAXIS1": func() HDU {
			return withHeaders(base(), Headers{"NAXIS1": "0"})
		},
		"invalid NAXIS2": func() HDU {
			return withHeaders(base(), Headers{"NAXIS2": "-1"})
		},
		"missing TFIELDS": func() HDU {
			return withoutHeaders(base(), "TFIELDS")
		},
		"negative TFIELDS": func() HDU {
			return withHeaders(base(), Headers{"TFIELDS": "-1"})
		},
		"data too short": func() HDU {
			u := base()
			u.Data = u.Data[:len(u.Data)-1]
			return u
		},
		"missing TFORM": func() HDU {
			return withoutHeaders(base(), "TFORM2")
		},
		"missing TBCOL": func() HDU {
			return withoutHeaders(base(), "TBCOL1")
		},
		"invalid TBCOL": func() HDU {
			return withHeaders(base(), Headers{"TBCOL1": "x"})
		},
		"TBCOL zero": func() HDU {
			return withHeaders(base(), Headers{"TBCOL1": "0"})
		},
		"field exceeds row width": func() HDU {
			return withHeaders(base(), Headers{"TBCOL2": "5"})
		},
		"unsupported ASCII format": func() HDU {
			return withHeaders(base(), Headers{"TFORM1": "X3"})
		},
		"decimal width for I format": func() HDU {
			return withHeaders(base(), Headers{"TFORM1": "I3.2"})
		},
	}

	for name, build := range tests {
		t.Run(name, func(t *testing.T) {
			tbl, err := ToTable(build())
			if err == nil {
				t.Errorf("ToTable() error=nil, want error")
			}

			if tbl != nil {
				t.Errorf("ToTable() table=%v, want nil", tbl)
			}
		})
	}
}

func TestTableColumn(t *testing.T) {
	tests := map[string]struct {
		tbl  *Table
		col  string
		want []any
	}{
		"values in row order": {
			tbl: newTestTable([]string{"A", "B"},
				[]any{int64(1), "x"},
				[]any{int64(2), "y"},
			),
			col:  "A",
			want: []any{int64(1), int64(2)},
		},
		"NaN and nil values as stored": {
			tbl: newTestTable([]string{"F"},
				[]any{math.NaN()},
				[]any{nil},
			),
			col:  "F",
			want: []any{math.NaN(), nil},
		},
		"table without rows returns empty slice": {
			tbl:  newTestTable([]string{"A"}),
			col:  "A",
			want: []any{},
		},
		"missing column returns nil": {
			tbl:  newTestTable([]string{"A"}, []any{int64(1)}),
			col:  "Z",
			want: nil,
		},
	}

	for name, tt := range tests {
		t.Run(name, func(t *testing.T) {
			got := tt.tbl.Column(tt.col)
			if (got == nil) != (tt.want == nil) {
				t.Fatalf("Column(%q) nil=%v want nil=%v", tt.col, got == nil, tt.want == nil)
			}

			if !slices.EqualFunc(got, tt.want, sameValue) {
				t.Errorf("Column(%q)=%v want %v", tt.col, got, tt.want)
			}

			// The returned slice is a copy, so changing it must not change the table.
			if len(got) > 0 {
				orig := slices.Clone(tt.tbl.Data[tt.col])
				got[0] = "changed"
				if !slices.EqualFunc(tt.tbl.Data[tt.col], orig, sameValue) {
					t.Errorf("modifying Column(%q) result changed the table", tt.col)
				}
			}
		})
	}
}

func TestTableForEachRow(t *testing.T) {
	tests := map[string]struct {
		tbl     *Table
		nilFn   bool
		wantIx  []int
		wantRow []Row
	}{
		"calls fn for every row in order": {
			tbl: newTestTable([]string{"A", "B"},
				[]any{int64(1), "x"},
				[]any{int64(2), "y"},
			),
			wantIx: []int{0, 1},
			wantRow: []Row{
				{"A": int64(1), "B": "x"},
				{"A": int64(2), "B": "y"},
			},
		},
		"table without rows never calls fn": {
			tbl: newTestTable([]string{"A"}),
		},
		"nil fn does nothing": {
			tbl:   newTestTable([]string{"A"}, []any{int64(1)}),
			nilFn: true,
		},
	}

	for name, tt := range tests {
		t.Run(name, func(t *testing.T) {
			var fn func(row Row, ix int)
			var gotIx []int
			var gotRows []Row

			if !tt.nilFn {
				fn = func(row Row, ix int) {
					gotIx = append(gotIx, ix)
					gotRows = append(gotRows, maps.Clone(row))

					// The row is a copy, so changing it must not change the table.
					for k := range row {
						row[k] = "changed"
					}
				}
			}

			tt.tbl.ForEachRow(fn)

			if !slices.Equal(gotIx, tt.wantIx) {
				t.Errorf("indexes=%v want %v", gotIx, tt.wantIx)
			}

			if len(gotRows) != len(tt.wantRow) {
				t.Fatalf("rows=%d want %d", len(gotRows), len(tt.wantRow))
			}

			for i, want := range tt.wantRow {
				if !maps.EqualFunc(gotRows[i], want, sameValue) {
					t.Errorf("row %d=%v want %v", i, gotRows[i], want)
				}

				if !maps.EqualFunc(tt.tbl.Row(i), want, sameValue) {
					t.Errorf("table row %d=%v want %v", i, tt.tbl.Row(i), want)
				}
			}
		})
	}
}

func TestTableFilter(t *testing.T) {
	tests := map[string]struct {
		tbl       *Table
		predicate func(row Row, ix int) bool
		want      *Table
	}{
		"keep if predicate is true": {
			tbl: newTestTable([]string{"A", "B"},
				[]any{int64(1), "a"},
				[]any{int64(2), "b"},
				[]any{int64(3), "c"},
			),
			predicate: func(row Row, _ int) bool {
				return row["A"].(int64) > 1
			},
			want: newTestTable([]string{"A", "B"},
				[]any{int64(2), "b"},
				[]any{int64(3), "c"},
			),
		},
		"predicate receives the original index": {
			tbl: newTestTable([]string{"A", "B"},
				[]any{int64(1), "a"},
				[]any{int64(2), "b"},
				[]any{int64(3), "c"},
			),
			predicate: func(_ Row, ix int) bool {
				return ix != 1
			},
			want: newTestTable([]string{"A", "B"},
				[]any{int64(1), "a"},
				[]any{int64(3), "c"},
			),
		},
		"all rows removed": {
			tbl: newTestTable([]string{"A", "B"},
				[]any{int64(1), "a"},
				[]any{int64(2), "b"},
			),
			predicate: func(Row, int) bool { return false },
			want:      newTestTable([]string{"A", "B"}),
		},
		"all rows kept": {
			tbl: newTestTable([]string{"A", "B"},
				[]any{int64(1), "a"},
				[]any{int64(2), "b"},
			),
			predicate: func(Row, int) bool { return true },
			want: newTestTable([]string{"A", "B"},
				[]any{int64(1), "a"},
				[]any{int64(2), "b"},
			),
		},
		"table without rows stays empty": {
			tbl:       newTestTable([]string{"A", "B"}),
			predicate: func(Row, int) bool { return true },
			want:      newTestTable([]string{"A", "B"}),
		},
		"nil predicate does nothing": {
			tbl: newTestTable([]string{"A", "B"},
				[]any{int64(1), "a"},
				[]any{int64(2), "b"},
			),
			want: newTestTable([]string{"A", "B"},
				[]any{int64(1), "a"},
				[]any{int64(2), "b"},
			),
		},
	}

	for name, tt := range tests {
		t.Run(name, func(t *testing.T) {
			tt.tbl.Filter(tt.predicate)

			wantSameTable(t, tt.tbl, tt.want)
		})
	}
}

func TestTableFilterColumn(t *testing.T) {
	tests := map[string]struct {
		tbl       *Table
		column    string
		predicate func(val any, ix int) bool
		want      *Table
	}{
		"keeps rows where predicate on column value is true": {
			tbl: newTestTable([]string{"A", "B"},
				[]any{int64(1), "a"},
				[]any{int64(2), "b"},
				[]any{int64(3), "c"},
			),
			column: "A",
			predicate: func(val any, _ int) bool {
				return val.(int64) >= 2
			},
			want: newTestTable([]string{"A", "B"},
				[]any{int64(2), "b"},
				[]any{int64(3), "c"},
			),
		},
		"predicate receives the value of the column": {
			tbl: newTestTable([]string{"A", "B"},
				[]any{int64(1), "a"},
				[]any{int64(2), "b"},
				[]any{int64(3), "c"},
			),
			column: "B",
			predicate: func(val any, _ int) bool {
				return val == "b"
			},
			want: newTestTable([]string{"A", "B"},
				[]any{int64(2), "b"},
			),
		},
		"predicate receives the original index": {
			tbl: newTestTable([]string{"A", "B"},
				[]any{int64(1), "a"},
				[]any{int64(2), "b"},
				[]any{int64(3), "c"},
			),
			column: "A",
			predicate: func(_ any, ix int) bool {
				return ix != 0
			},
			want: newTestTable([]string{"A", "B"},
				[]any{int64(2), "b"},
				[]any{int64(3), "c"},
			),
		},
		"nil values are passed to predicate": {
			tbl: newTestTable([]string{"A", "B"},
				[]any{nil, "a"},
				[]any{int64(2), "b"},
				[]any{nil, "c"},
			),
			column: "A",
			predicate: func(val any, _ int) bool {
				return val == nil
			},
			want: newTestTable([]string{"A", "B"},
				[]any{nil, "a"},
				[]any{nil, "c"},
			),
		},
		"all rows removed": {
			tbl: newTestTable([]string{"A", "B"},
				[]any{int64(1), "a"},
				[]any{int64(2), "b"},
			),
			column:    "A",
			predicate: func(any, int) bool { return false },
			want:      newTestTable([]string{"A", "B"}),
		},
		"table without rows stays empty": {
			tbl:       newTestTable([]string{"A"}),
			column:    "A",
			predicate: func(any, int) bool { return true },
			want:      newTestTable([]string{"A"}),
		},
		"missing column does nothing": {
			tbl: newTestTable([]string{"A", "B"},
				[]any{int64(1), "a"},
				[]any{int64(2), "b"},
			),
			column:    "Z",
			predicate: func(any, int) bool { return false },
			want: newTestTable([]string{"A", "B"},
				[]any{int64(1), "a"},
				[]any{int64(2), "b"},
			),
		},
		"nil predicate does nothing": {
			tbl: newTestTable([]string{"A", "B"},
				[]any{int64(1), "a"},
				[]any{int64(2), "b"},
			),
			column: "A",
			want: newTestTable([]string{"A", "B"},
				[]any{int64(1), "a"},
				[]any{int64(2), "b"},
			),
		},
	}

	for name, tt := range tests {
		t.Run(name, func(t *testing.T) {
			tt.tbl.FilterColumn(tt.column, tt.predicate)
			wantSameTable(t, tt.tbl, tt.want)
		})
	}
}

func TestTableMap(t *testing.T) {
	tests := map[string]struct {
		tbl   *Table
		mapFn func(row Row, ix int) Row
		want  *Table
	}{
		"updates values of every row": {
			tbl: newTestTable([]string{"A", "B"},
				[]any{int64(1), "x"},
				[]any{int64(2), "y"},
			),
			mapFn: func(row Row, _ int) Row {
				row["B"] = row["A"].(int64) * 10
				return row
			},
			want: newTestTable([]string{"A", "B"},
				[]any{int64(1), int64(10)},
				[]any{int64(2), int64(20)},
			),
		},
		"row index is passed to mapFn": {
			tbl: newTestTable([]string{"A", "B"},
				[]any{int64(1), "x"},
				[]any{int64(2), "y"},
			),
			mapFn: func(row Row, ix int) Row {
				row["B"] = int64(ix)
				return row
			},
			want: newTestTable([]string{"A", "B"},
				[]any{int64(1), int64(0)},
				[]any{int64(2), int64(1)},
			),
		},
		"returned row is ignored": {
			tbl: newTestTable([]string{"A", "B"},
				[]any{int64(1), "x"},
				[]any{int64(2), "y"},
			),
			mapFn: func(row Row, _ int) Row {
				row["A"] = int64(-1)
				return Row{"A": "ignored", "B": "ignored"}
			},
			want: newTestTable([]string{"A", "B"},
				[]any{int64(-1), "x"},
				[]any{int64(-1), "y"},
			),
		},
		"deleted key stores nil": {
			tbl: newTestTable([]string{"A", "B"},
				[]any{int64(1), "x"},
				[]any{int64(2), "y"},
			),
			mapFn: func(row Row, _ int) Row {
				delete(row, "A")
				return row
			},
			want: newTestTable([]string{"A", "B"},
				[]any{nil, "x"},
				[]any{nil, "y"},
			),
		},
		"table without rows stays empty": {
			tbl: newTestTable([]string{"A"}),
			mapFn: func(row Row, _ int) Row {
				row["A"] = int64(0)
				return row
			},
			want: newTestTable([]string{"A"}),
		},
		"nil mapFn does nothing": {
			tbl: newTestTable([]string{"A", "B"},
				[]any{int64(1), "x"},
				[]any{int64(2), "y"},
			),
			want: newTestTable([]string{"A", "B"},
				[]any{int64(1), "x"},
				[]any{int64(2), "y"},
			),
		},
	}

	for name, tt := range tests {
		t.Run(name, func(t *testing.T) {
			tt.tbl.Map(tt.mapFn)

			wantSameTable(t, tt.tbl, tt.want)
		})
	}
}

func TestTableSort(t *testing.T) {
	tests := map[string]struct {
		tbl   *Table
		cmpFn func(a, b Row) int
		want  *Table
	}{
		"ascending by int column moves whole rows": {
			tbl: newTestTable([]string{"A", "B"},
				[]any{int64(3), "c"},
				[]any{int64(1), "a"},
				[]any{int64(2), "b"},
			),
			cmpFn: func(a, b Row) int { return cmpInt64(a["A"], b["A"]) },
			want: newTestTable([]string{"A", "B"},
				[]any{int64(1), "a"},
				[]any{int64(2), "b"},
				[]any{int64(3), "c"},
			),
		},
		"descending by int column": {
			tbl: newTestTable([]string{"A", "B"},
				[]any{int64(1), "a"},
				[]any{int64(3), "c"},
				[]any{int64(2), "b"},
			),
			cmpFn: func(a, b Row) int { return cmpInt64(b["A"], a["A"]) },
			want: newTestTable([]string{"A", "B"},
				[]any{int64(3), "c"},
				[]any{int64(2), "b"},
				[]any{int64(1), "a"},
			),
		},
		"by string column": {
			tbl: newTestTable([]string{"A", "B"},
				[]any{int64(1), "pear"},
				[]any{int64(2), "apple"},
				[]any{int64(3), "fig"},
			),
			cmpFn: func(a, b Row) int { return cmpString(a["B"], b["B"]) },
			want: newTestTable([]string{"A", "B"},
				[]any{int64(2), "apple"},
				[]any{int64(3), "fig"},
				[]any{int64(1), "pear"},
			),
		},
		"ties keep original order": {
			tbl: newTestTable([]string{"A", "B"},
				[]any{int64(2), "a"},
				[]any{int64(1), "b"},
				[]any{int64(2), "c"},
				[]any{int64(1), "d"},
			),
			cmpFn: func(a, b Row) int { return cmpInt64(a["A"], b["A"]) },
			want: newTestTable([]string{"A", "B"},
				[]any{int64(1), "b"},
				[]any{int64(1), "d"},
				[]any{int64(2), "a"},
				[]any{int64(2), "c"},
			),
		},
		"sorts by several columns": {
			tbl: newTestTable([]string{"A", "B"},
				[]any{int64(2), "b"},
				[]any{int64(1), "z"},
				[]any{int64(2), "a"},
				[]any{int64(1), "a"},
			),
			cmpFn: func(a, b Row) int {
				if c := cmpInt64(a["A"], b["A"]); c != 0 {
					return c
				}

				return cmpString(a["B"], b["B"])
			},
			want: newTestTable([]string{"A", "B"},
				[]any{int64(1), "a"},
				[]any{int64(1), "z"},
				[]any{int64(2), "a"},
				[]any{int64(2), "b"},
			),
		},
		"single row stays unchanged": {
			tbl: newTestTable([]string{"A"},
				[]any{int64(1)},
			),
			cmpFn: func(a, b Row) int { return cmpInt64(a["A"], b["A"]) },
			want: newTestTable([]string{"A"},
				[]any{int64(1)},
			),
		},
		"table without rows stays empty": {
			tbl:   newTestTable([]string{"A", "B"}),
			cmpFn: func(a, b Row) int { return cmpInt64(a["A"], b["A"]) },
			want:  newTestTable([]string{"A", "B"}),
		},
		"nil cmpFn does nothing": {
			tbl: newTestTable([]string{"A", "B"},
				[]any{int64(3), "c"},
				[]any{int64(1), "a"},
			),
			want: newTestTable([]string{"A", "B"},
				[]any{int64(3), "c"},
				[]any{int64(1), "a"},
			),
		},
	}

	for name, tt := range tests {
		t.Run(name, func(t *testing.T) {
			tt.tbl.Sort(tt.cmpFn)
			wantSameTable(t, tt.tbl, tt.want)
		})
	}
}

func TestTableSortColumn(t *testing.T) {
	tests := map[string]struct {
		tbl    *Table
		column string
		cmpFn  func(a, b any) int
		want   *Table
	}{
		"ascending by int column moves whole rows": {
			tbl: newTestTable([]string{"A", "B"},
				[]any{int64(3), "c"},
				[]any{int64(1), "a"},
				[]any{int64(2), "b"},
			),
			column: "A",
			cmpFn:  cmpInt64,
			want: newTestTable([]string{"A", "B"},
				[]any{int64(1), "a"},
				[]any{int64(2), "b"},
				[]any{int64(3), "c"},
			),
		},
		"descending by int column": {
			tbl: newTestTable([]string{"A", "B"},
				[]any{int64(1), "a"},
				[]any{int64(3), "c"},
				[]any{int64(2), "b"},
			),
			column: "A",
			cmpFn:  func(a, b any) int { return cmpInt64(b, a) },
			want: newTestTable([]string{"A", "B"},
				[]any{int64(3), "c"},
				[]any{int64(2), "b"},
				[]any{int64(1), "a"},
			),
		},
		"by string column sorts the other columns too": {
			tbl: newTestTable([]string{"A", "B"},
				[]any{int64(1), "pear"},
				[]any{int64(2), "apple"},
				[]any{int64(3), "fig"},
			),
			column: "B",
			cmpFn:  cmpString,
			want: newTestTable([]string{"A", "B"},
				[]any{int64(2), "apple"},
				[]any{int64(3), "fig"},
				[]any{int64(1), "pear"},
			),
		},
		"ties keep original order": {
			tbl: newTestTable([]string{"A", "B"},
				[]any{int64(2), "a"},
				[]any{int64(1), "b"},
				[]any{int64(2), "c"},
				[]any{int64(1), "d"},
			),
			column: "A",
			cmpFn:  cmpInt64,
			want: newTestTable([]string{"A", "B"},
				[]any{int64(1), "b"},
				[]any{int64(1), "d"},
				[]any{int64(2), "a"},
				[]any{int64(2), "c"},
			),
		},
		"nil values are passed to cmpFn": {
			tbl: newTestTable([]string{"A", "B"},
				[]any{int64(2), "x"},
				[]any{nil, "n"},
				[]any{int64(1), "y"},
			),
			column: "A",
			cmpFn: func(a, b any) int {
				switch {
				case a == nil && b == nil:
					return 0
				case a == nil:
					return -1
				case b == nil:
					return 1
				}

				return cmpInt64(a, b)
			},
			want: newTestTable([]string{"A", "B"},
				[]any{nil, "n"},
				[]any{int64(1), "y"},
				[]any{int64(2), "x"},
			),
		},
		"table without rows stays empty": {
			tbl:    newTestTable([]string{"A", "B"}),
			column: "A",
			cmpFn:  cmpInt64,
			want:   newTestTable([]string{"A", "B"}),
		},
		"missing column does nothing": {
			tbl: newTestTable([]string{"A", "B"},
				[]any{int64(2), "b"},
				[]any{int64(1), "a"},
			),
			column: "Z",
			cmpFn:  cmpInt64,
			want: newTestTable([]string{"A", "B"},
				[]any{int64(2), "b"},
				[]any{int64(1), "a"},
			),
		},
		"nil cmpFn does nothing": {
			tbl: newTestTable([]string{"A", "B"},
				[]any{int64(2), "b"},
				[]any{int64(1), "a"},
			),
			column: "A",
			want: newTestTable([]string{"A", "B"},
				[]any{int64(2), "b"},
				[]any{int64(1), "a"},
			),
		},
	}

	for name, tt := range tests {
		t.Run(name, func(t *testing.T) {
			tt.tbl.SortColumn(tt.column, tt.cmpFn)
			wantSameTable(t, tt.tbl, tt.want)
		})
	}
}

func TestTableDeleteColumn(t *testing.T) {
	tests := map[string]struct {
		tbl    *Table
		column string
		want   *Table
	}{
		"removes the first column and keeps the order of others": {
			tbl: newTestTable([]string{"A", "B", "C"},
				[]any{int64(1), "x", 1.5},
				[]any{int64(2), "y", 2.5},
			),
			column: "A",
			want: newTestTable([]string{"B", "C"},
				[]any{"x", 1.5},
				[]any{"y", 2.5},
			),
		},
		"removes the middle column": {
			tbl: newTestTable([]string{"A", "B", "C"},
				[]any{int64(1), "x", 1.5},
				[]any{int64(2), "y", 2.5},
			),
			column: "B",
			want: newTestTable([]string{"A", "C"},
				[]any{int64(1), 1.5},
				[]any{int64(2), 2.5},
			),
		},
		"removes the last column": {
			tbl: newTestTable([]string{"A", "B"},
				[]any{int64(1), "x"},
				[]any{int64(2), "y"},
			),
			column: "B",
			want: newTestTable([]string{"A"},
				[]any{int64(1)},
				[]any{int64(2)},
			),
		},
		"table without rows loses the column": {
			tbl:    newTestTable([]string{"A", "B"}),
			column: "A",
			want:   newTestTable([]string{"B"}),
		},
		"column without Columns entry resets row count when no columns remain": {
			tbl: func() *Table {
				tbl := newTestTable([]string{"A"},
					[]any{int64(1)},
					[]any{int64(2)},
				)
				tbl.Columns = nil

				return tbl
			}(),
			column: "A",
			want:   newTestTable(nil),
		},
		"missing column does nothing": {
			tbl: newTestTable([]string{"A", "B"},
				[]any{int64(1), "x"},
			),
			column: "Z",
			want: newTestTable([]string{"A", "B"},
				[]any{int64(1), "x"},
			),
		},
	}

	for name, tt := range tests {
		t.Run(name, func(t *testing.T) {
			tt.tbl.DeleteColumn(tt.column)

			wantSameTable(t, tt.tbl, tt.want)

			if _, ok := tt.tbl.Data[tt.column]; ok {
				t.Errorf("column %q still present in Data", tt.column)
			}
		})
	}
}

func TestTableDeleteRow(t *testing.T) {
	tests := map[string]struct {
		tbl  *Table
		ix   int
		want *Table
	}{
		"removes the first row": {
			tbl: newTestTable([]string{"A", "B"},
				[]any{int64(1), "a"},
				[]any{int64(2), "b"},
				[]any{int64(3), "c"},
			),
			ix: 0,
			want: newTestTable([]string{"A", "B"},
				[]any{int64(2), "b"},
				[]any{int64(3), "c"},
			),
		},
		"removes the middle row": {
			tbl: newTestTable([]string{"A", "B"},
				[]any{int64(1), "a"},
				[]any{int64(2), "b"},
				[]any{int64(3), "c"},
			),
			ix: 1,
			want: newTestTable([]string{"A", "B"},
				[]any{int64(1), "a"},
				[]any{int64(3), "c"},
			),
		},
		"removes the last row": {
			tbl: newTestTable([]string{"A", "B"},
				[]any{int64(1), "a"},
				[]any{int64(2), "b"},
			),
			ix: 1,
			want: newTestTable([]string{"A", "B"},
				[]any{int64(1), "a"},
			),
		},
		"removes the only row": {
			tbl: newTestTable([]string{"A"},
				[]any{int64(1)},
			),
			ix:   0,
			want: newTestTable([]string{"A"}),
		},
		"negative index does nothing": {
			tbl: newTestTable([]string{"A"},
				[]any{int64(1)},
				[]any{int64(2)},
			),
			ix: -1,
			want: newTestTable([]string{"A"},
				[]any{int64(1)},
				[]any{int64(2)},
			),
		},
		"index equal to row count does nothing": {
			tbl: newTestTable([]string{"A"},
				[]any{int64(1)},
				[]any{int64(2)},
			),
			ix: 2,
			want: newTestTable([]string{"A"},
				[]any{int64(1)},
				[]any{int64(2)},
			),
		},
		"index beyond row count does nothing": {
			tbl: newTestTable([]string{"A"},
				[]any{int64(1)},
			),
			ix: 5,
			want: newTestTable([]string{"A"},
				[]any{int64(1)},
			),
		},
		"table without rows does nothing": {
			tbl:  newTestTable([]string{"A"}),
			ix:   0,
			want: newTestTable([]string{"A"}),
		},
	}

	for name, tt := range tests {
		t.Run(name, func(t *testing.T) {
			tt.tbl.DeleteRow(tt.ix)
			wantSameTable(t, tt.tbl, tt.want)
		})
	}
}

func TestTableClone(t *testing.T) {
	// metaTable returns a table with metadata set, so Clone must copy it too.
	metaTable := func() *Table {
		tbl := newTestTable([]string{"A", "B"},
			[]any{int64(1), "x"},
			[]any{int64(2), "y"},
		)
		tbl.Type = ExtBinTable
		tbl.ExtName = "OBS"
		tbl.Headers = Headers{"EXTNAME": "OBS", "TFIELDS": "2"}

		return tbl
	}

	tests := map[string]struct {
		tbl    *Table
		mutate func(c *Table)
		want   *Table
	}{
		"clone has the same content": {
			tbl: newTestTable([]string{"A", "B"},
				[]any{int64(1), "x"},
				[]any{int64(2), "y"},
			),
			want: newTestTable([]string{"A", "B"},
				[]any{int64(1), "x"},
				[]any{int64(2), "y"},
			),
		},
		"clone copies metadata and headers": {
			tbl:  metaTable(),
			want: metaTable(),
		},
		"clone of table without rows": {
			tbl:  newTestTable([]string{"A"}),
			want: newTestTable([]string{"A"}),
		},
		"changing values in clone keeps original": {
			tbl: newTestTable([]string{"A", "B"},
				[]any{int64(1), "x"},
				[]any{int64(2), "y"},
			),
			mutate: func(c *Table) {
				c.Map(func(row Row, _ int) Row {
					row["A"] = int64(0)
					return row
				})
			},
			want: newTestTable([]string{"A", "B"},
				[]any{int64(1), "x"},
				[]any{int64(2), "y"},
			),
		},
		"changing slice element in clone keeps original": {
			tbl: newTestTable([]string{"A", "B"},
				[]any{int64(1), "x"},
				[]any{int64(2), "y"},
			),
			mutate: func(c *Table) {
				c.Data["A"][0] = int64(99)
			},
			want: newTestTable([]string{"A", "B"},
				[]any{int64(1), "x"},
				[]any{int64(2), "y"},
			),
		},
		"removing rows from clone keeps original": {
			tbl: newTestTable([]string{"A", "B"},
				[]any{int64(1), "x"},
				[]any{int64(2), "y"},
			),
			mutate: func(c *Table) {
				c.DeleteRow(0)
			},
			want: newTestTable([]string{"A", "B"},
				[]any{int64(1), "x"},
				[]any{int64(2), "y"},
			),
		},
		"filtering clone keeps original": {
			tbl: newTestTable([]string{"A", "B"},
				[]any{int64(1), "x"},
				[]any{int64(2), "y"},
			),
			mutate: func(c *Table) {
				c.Filter(func(Row, int) bool { return false })
			},
			want: newTestTable([]string{"A", "B"},
				[]any{int64(1), "x"},
				[]any{int64(2), "y"},
			),
		},
		"removing columns from clone keeps original": {
			tbl: newTestTable([]string{"A", "B"},
				[]any{int64(1), "x"},
				[]any{int64(2), "y"},
			),
			mutate: func(c *Table) {
				c.DeleteColumn("A")
			},
			want: newTestTable([]string{"A", "B"},
				[]any{int64(1), "x"},
				[]any{int64(2), "y"},
			),
		},
		"renaming column in clone keeps original": {
			tbl: newTestTable([]string{"A", "B"},
				[]any{int64(1), "x"},
			),
			mutate: func(c *Table) {
				c.Columns[0] = "Z"
			},
			want: newTestTable([]string{"A", "B"},
				[]any{int64(1), "x"},
			),
		},
		"changing headers in clone keeps original": {
			tbl: metaTable(),
			mutate: func(c *Table) {
				c.Headers["EXTNAME"] = "CHANGED"
			},
			want: metaTable(),
		},
	}

	for name, tt := range tests {
		t.Run(name, func(t *testing.T) {
			clone := tt.tbl.Clone()
			if clone == tt.tbl {
				t.Fatal("Clone() returned the same table")
			}

			wantSameTable(t, clone, tt.want)

			if tt.mutate != nil {
				tt.mutate(clone)

				wantSameTable(t, tt.tbl, tt.want)
			}
		})
	}
}

// binCol describes a single column of a test BINTABLE. width is the column width in
// bytes and cells holds the raw big-endian bytes of each row, zero padded to width.
type binCol struct {
	form  string
	width int
	cells [][]byte
}

// binTableHDU builds a BINTABLE HDU of rows rows. The row width is the sum of the column
// widths. heap is appended after the rows and PCOUNT is set to its length. Keys from extra
// are set on the header after the generated cards, so they override them.
func binTableHDU(rows int, cols []binCol, heap []byte, extra Headers) HDU {
	rowWidth := 0
	for _, c := range cols {
		rowWidth += c.width
	}

	h := Headers{
		"XTENSION": "BINTABLE",
		"BITPIX":   "8",
		"NAXIS":    "2",
		"NAXIS1":   strconv.Itoa(rowWidth),
		"NAXIS2":   strconv.Itoa(rows),
		"PCOUNT":   strconv.Itoa(len(heap)),
		"GCOUNT":   "1",
		"TFIELDS":  strconv.Itoa(len(cols)),
	}

	data := make([]byte, rowWidth*rows, rowWidth*rows+len(heap))
	off := 0
	for i, c := range cols {
		h["TFORM"+strconv.Itoa(i+1)] = c.form
		for r, cell := range c.cells {
			copy(data[r*rowWidth+off:r*rowWidth+off+c.width], cell)
		}

		off += c.width
	}

	data = append(data, heap...)
	maps.Copy(h, extra)

	return HDU{Headers: h, Data: data}
}

// bits32 returns the big-endian IEEE 754 encoding of f.
func bits32(f float32) []byte {
	return binary.BigEndian.AppendUint32(nil, math.Float32bits(f))
}

// bits64 returns the big-endian IEEE 754 encoding of f.
func bits64(f float64) []byte {
	return binary.BigEndian.AppendUint64(nil, math.Float64bits(f))
}

// asciiCol describes a single column of a test ASCII table. bcol is the
// 1-based starting byte (TBCOLn) and values holds the raw field text per row.
type asciiCol struct {
	form   string
	bcol   int
	values []string
}

// asciiTableHDU builds an ASCII TABLE HDU of rows rows, each rowWidth bytes
// wide. Fields are placed at TBCOLn, the remaining bytes are spaces. Keys from
// extra are set on the header after the generated cards, so they override them.
func asciiTableHDU(rowWidth, rows int, cols []asciiCol, extra Headers) HDU {
	h := Headers{
		"XTENSION": "TABLE",
		"BITPIX":   "8",
		"NAXIS":    "2",
		"NAXIS1":   strconv.Itoa(rowWidth),
		"NAXIS2":   strconv.Itoa(rows),
		"PCOUNT":   "0",
		"GCOUNT":   "1",
		"TFIELDS":  strconv.Itoa(len(cols)),
	}

	data := []byte(strings.Repeat(" ", rowWidth*rows))
	for i, c := range cols {
		n := strconv.Itoa(i + 1)
		h["TFORM"+n] = c.form
		h["TBCOL"+n] = strconv.Itoa(c.bcol)

		for r, v := range c.values {
			copy(data[r*rowWidth+c.bcol-1:], v)
		}
	}

	maps.Copy(h, extra)

	return HDU{Headers: h, Data: data}
}

// withHeaders sets the given cards on u and returns it.
func withHeaders(u HDU, kv Headers) HDU {
	maps.Copy(u.Headers, kv)
	return u
}

// withoutHeaders removes the given cards from u and returns it.
func withoutHeaders(u HDU, keys ...string) HDU {
	for _, k := range keys {
		delete(u.Headers, k)
	}
	return u
}

// newTestTable returns a Table with the given columns and rows. Each row must
// hold one value per column, in the order of cols.
func newTestTable(cols []string, rows ...[]any) *Table {
	tbl := &Table{
		RowCount: len(rows),
		Columns:  slices.Clone(cols),
		Data:     make(map[string][]any, len(cols)),
	}

	for i, col := range cols {
		vals := make([]any, len(rows))
		for r, row := range rows {
			vals[r] = row[i]
		}

		tbl.Data[col] = vals
	}

	return tbl
}

// wantSameTable checks that got has the same metadata, columns and values as want.
func wantSameTable(t *testing.T, got, want *Table) {
	t.Helper()

	if got.Type != want.Type {
		t.Errorf("Type=%q want %q", got.Type, want.Type)
	}

	if got.ExtName != want.ExtName {
		t.Errorf("ExtName=%q want %q", got.ExtName, want.ExtName)
	}

	if got.RowCount != want.RowCount {
		t.Errorf("RowCount=%d want %d", got.RowCount, want.RowCount)
	}

	if !slices.Equal(got.Columns, want.Columns) {
		t.Errorf("Columns=%v want %v", got.Columns, want.Columns)
	}

	if !maps.Equal(got.Headers, want.Headers) {
		t.Errorf("Headers=%v want %v", got.Headers, want.Headers)
	}

	if len(got.Data) != len(want.Data) {
		t.Errorf("columns=%d want %d", len(got.Data), len(want.Data))
	}

	for col, vals := range want.Data {
		wantAnyColumn(t, got, col, vals)
	}
}

// sameValue compares two table values, treating NaN as equal to NaN.
func sameValue(a, b any) bool {
	fa, aok := a.(float64)
	fb, bok := b.(float64)
	if aok && bok && math.IsNaN(fa) && math.IsNaN(fb) {
		return true
	}

	return reflect.DeepEqual(a, b)
}

// wantAnyColumn checks the values of the named column against want.
func wantAnyColumn(t *testing.T, tbl *Table, name string, want []any) {
	t.Helper()

	got, ok := tbl.Data[name]
	if !ok {
		t.Errorf("column %q missing", name)
		return
	}

	if len(got) != len(want) {
		t.Errorf("column %q len=%d want %d", name, len(got), len(want))
		return
	}

	for i := range want {
		if !sameValue(got[i], want[i]) {
			t.Errorf(
				"column %q row %d=%v (%T) want %v (%T)",
				name, i, got[i], got[i], want[i], want[i],
			)
		}
	}
}

func cmpInt64(a, b any) int {
	return cmp.Compare(a.(int64), b.(int64))
}

func cmpString(a, b any) int {
	return cmp.Compare(a.(string), b.(string))
}
