package fits

import (
	"cmp"
	"encoding/binary"
	"math"
	"reflect"
	"slices"
	"strconv"
	"strings"
	"testing"
)

func TestToTable_Acii(t *testing.T) {
	tests := map[string]struct {
		hdu     HDU
		wantErr bool
		check   func(t *testing.T, tbl *Table)
	}{
		"ascii string": {
			hdu: asciiTableHDU(5, 3, []asciiColSpec{
				{form: "A5", bcol: 1, values: []string{"abc  ", "de   ", "fgh  "}},
			}),
			check: func(t *testing.T, tbl *Table) {
				want := []string{"abc", "de", "fgh"}
				if !slices.Equal(tbl.Columns[0].(*TypedColumn[string]).Data, want) {
					t.Errorf("string=%v", tbl.Columns[0].(*TypedColumn[string]).Data)
				}
			},
		},
		"ascii int": {
			hdu: asciiTableHDU(5, 3, []asciiColSpec{
				{form: "I5", bcol: 1, values: []string{"  42 ", "  -7 ", "  0  "}},
			}),
			check: func(t *testing.T, tbl *Table) {
				if !slices.Equal(tbl.Columns[0].(*TypedColumn[int64]).Data, []int64{42, -7, 0}) {
					t.Error("int mismatch")
				}
			},
		},
		"ascii float F": {
			hdu: asciiTableHDU(6, 2, []asciiColSpec{
				{form: "F6.1", bcol: 1, values: []string{"  3.14", " -1.5 "}},
			}),
			check: func(t *testing.T, tbl *Table) {
				c := tbl.Columns[0].(*TypedColumn[float64])
				if math.Abs(c.Data[0]-3.14) > 0.001 || math.Abs(c.Data[1]+1.5) > 0.001 {
					t.Errorf("float=%v", c.Data)
				}
			},
		},
		"ascii float D exp": {
			hdu: asciiTableHDU(8, 2, []asciiColSpec{
				{form: "E8.2", bcol: 1, values: []string{" 1.5D+03", " 2.0d-01"}},
			}),
			check: func(t *testing.T, tbl *Table) {
				c := tbl.Columns[0].(*TypedColumn[float64])
				if math.Abs(c.Data[0]-1500) > 0.1 || math.Abs(c.Data[1]-0.2) > 0.001 {
					t.Errorf("D float=%v", c.Data)
				}
			},
		},
		"ascii int null blank": {
			hdu: asciiTableHDU(5, 3, []asciiColSpec{
				{form: "I5", bcol: 1, values: []string{"  42 ", "     ", "  0  "}},
			}),
			check: func(t *testing.T, tbl *Table) {
				c := tbl.Columns[0].(*TypedColumn[int64])
				if !c.Null[1] || c.Null[0] || c.Null[2] {
					t.Errorf("Null=%v want [false true false]", c.Null)
				}
			},
		},
		"ascii int null TNULL": {
			hdu: asciiTableHDUExtra(5, 3, []asciiColSpec{
				{form: "I5", bcol: 1, values: []string{"  99 ", "  42 ", "  99 "}},
			}, map[int]map[string]string{1: {"TNULL": "99"}}),
			check: func(t *testing.T, tbl *Table) {
				c := tbl.Columns[0].(*TypedColumn[int64])
				if !c.Null[0] || !c.Null[2] || c.Null[1] || c.Data[1] != 42 {
					t.Errorf("TNULL: Null=%v Data[1]=%d", c.Null, c.Data[1])
				}
			},
		},
		"ascii float null blank": {
			hdu: asciiTableHDU(6, 3, []asciiColSpec{
				{form: "F6.1", bcol: 1, values: []string{"  3.14", "      ", "  2.0 "}},
			}),
			check: func(t *testing.T, tbl *Table) {
				if !tbl.Columns[0].(*TypedColumn[float64]).Null[1] {
					t.Error("row 1 should be null")
				}
			},
		},
		"ascii multi col": {
			hdu: asciiTableHDU(11, 2, []asciiColSpec{
				{form: "A3", bcol: 1, values: []string{"abc", "xyz"}},
				{form: "I4", bcol: 4, values: []string{"  42", "  -1"}},
				{form: "F4.1", bcol: 8, values: []string{" 1.5", " 2.0"}},
			}),
			check: func(t *testing.T, tbl *Table) {
				if len(tbl.Columns) != 3 {
					t.Fatal("want 3 cols")
				}
				s := tbl.Columns[0].(*TypedColumn[string]).Data
				i := tbl.Columns[1].(*TypedColumn[int64]).Data
				if !slices.Equal(s, []string{"abc", "xyz"}) || !slices.Equal(i, []int64{42, -1}) {
					t.Error("multi-col mismatch")
				}
			},
		},
		"ascii TDIM": {
			hdu: asciiTableHDUExtra(5, 1, []asciiColSpec{
				{form: "I5", bcol: 1, values: []string{"  42 "}},
			}, map[int]map[string]string{1: {"TDIM": "(2,3)"}}),
			check: func(t *testing.T, tbl *Table) {
				if !slices.Equal(tbl.Columns[0].Meta().Dim, []int{2, 3}) {
					t.Errorf("Dim=%v", tbl.Columns[0].Meta().Dim)
				}
			},
		},
		"ascii TSCAL TZERO": {
			hdu: asciiTableHDUExtra(5, 1, []asciiColSpec{
				{form: "I5", bcol: 1, values: []string{"  42 "}},
			}, map[int]map[string]string{1: {"TSCAL": "2.5", "TZERO": "10.0"}}),
			check: func(t *testing.T, tbl *Table) {
				m := tbl.Columns[0].Meta()
				if m.Scale != 2.5 || m.Zero != 10.0 {
					t.Errorf("Scale=%v Zero=%v", m.Scale, m.Zero)
				}
				if tbl.Columns[0].(*TypedColumn[int64]).Data[0] != 42 {
					t.Error("data should not be scaled")
				}
			},
		},
		"ascii EXTNAME": {
			hdu: newAsciiTableHDU("FOO", 5, 1, []asciiColSpec{
				{form: "I5", bcol: 1, values: []string{"  42 "}},
			}),
			check: func(t *testing.T, tbl *Table) {
				if tbl.ExtName != "FOO" {
					t.Errorf("ExtName=%q", tbl.ExtName)
				}
			},
		},
		"ascii zero rows": {
			hdu: asciiTableHDU(5, 0, []asciiColSpec{{form: "A5", bcol: 1}}),
			check: func(t *testing.T, tbl *Table) {
				if tbl.RowCount != 0 || tbl.Columns[0].Len() != 0 {
					t.Error("zero rows mismatch")
				}
			},
		},
		"ascii non-zero PCOUNT": {
			hdu:     asciiTableHDUWithPcount(5, 1, 10),
			wantErr: true,
		},
		"ascii missing TFORM": {
			hdu: newHDU(Headers{
				"XTENSION": "TABLE", "BITPIX": "8", "NAXIS": "2",
				"NAXIS1": "5", "NAXIS2": "1", "TFIELDS": "1", "PCOUNT": "0",
			}, dryPadData([]byte("     "))),
			wantErr: true,
		},
		"ascii unsupported format": {
			hdu:     asciiTableHDU(5, 1, []asciiColSpec{{form: "X5", bcol: 1, values: []string{"     "}}}),
			wantErr: true,
		},
		"ascii TBCOL exceeds row": {
			hdu: newHDU(Headers{
				"XTENSION": "TABLE", "BITPIX": "8", "NAXIS": "2",
				"NAXIS1": "5", "NAXIS2": "1", "TFIELDS": "1", "PCOUNT": "0",
				"TFORM1": "A3", "TBCOL1": "4",
			}, dryPadData([]byte("abcde"))),
			wantErr: true,
		},
		"ascii invalid integer": {
			hdu:     asciiTableHDU(5, 1, []asciiColSpec{{form: "I5", bcol: 1, values: []string{"abc  "}}}),
			wantErr: true,
		},
		"ascii invalid float": {
			hdu:     asciiTableHDU(6, 1, []asciiColSpec{{form: "F6.1", bcol: 1, values: []string{"abc   "}}}),
			wantErr: true,
		},
		"invalid TDIM": {
			hdu: asciiTableHDUExtra(5, 1, []asciiColSpec{
				{form: "I5", bcol: 1, values: []string{"  42 "}},
			}, map[int]map[string]string{1: {"TDIM": "2,3"}}),
			wantErr: true,
		},
		"TBCOL zero": {
			hdu: newHDU(Headers{
				"XTENSION": "TABLE", "BITPIX": "8", "NAXIS": "2",
				"NAXIS1": "5", "NAXIS2": "1", "TFIELDS": "1", "PCOUNT": "0",
				"TFORM1": "A5", "TBCOL1": "0",
			}, dryPadData([]byte("abc  "))),
			wantErr: true,
		},
		// --- Error cases ---
		"non-table HDU": {
			hdu: newHDU(Headers{
				"XTENSION": "IMAGE", "BITPIX": "8", "NAXIS": "2",
				"NAXIS1": "2", "NAXIS2": "2",
			}, []byte{0, 0, 0, 0}),
			wantErr: true,
		},
		"NAXIS not 2": {
			hdu: newHDU(Headers{
				"XTENSION": "BINTABLE", "BITPIX": "8", "NAXIS": "1", "NAXIS1": "4",
			}, nil),
			wantErr: true,
		},
		"BITPIX not 8": {
			hdu: newHDU(Headers{
				"XTENSION": "BINTABLE", "BITPIX": "16", "NAXIS": "2",
				"NAXIS1": "4", "NAXIS2": "1", "TFIELDS": "1", "PCOUNT": "0",
			}, nil),
			wantErr: true,
		},
		"negative NAXIS1": {
			hdu: binHDUExtra(4, 1, "1J", bigInt32(42),
				map[string]string{"NAXIS1": "-1"}),
			wantErr: true,
		},
		"missing TFIELDS": {
			hdu: newHDU(Headers{
				"XTENSION": "BINTABLE", "BITPIX": "8", "NAXIS": "2",
				"NAXIS1": "4", "NAXIS2": "1", "PCOUNT": "0",
			}, nil),
			wantErr: true,
		},
		"negative PCOUNT": {
			hdu: newHDU(Headers{
				"XTENSION": "BINTABLE", "BITPIX": "8", "NAXIS": "2",
				"NAXIS1": "4", "NAXIS2": "1", "TFIELDS": "1", "PCOUNT": "-1",
			}, nil),
			wantErr: true,
		},
		"data too short heap": {
			hdu: newHDU(Headers{
				"XTENSION": "BINTABLE", "BITPIX": "8", "NAXIS": "2",
				"NAXIS1": "4", "NAXIS2": "1", "TFIELDS": "1",
				"PCOUNT": "100", "TFORM1": "1J",
			}, bigInt32(42)),
			wantErr: true,
		},
		"col width exceeds row": {
			hdu: newHDU(Headers{
				"XTENSION": "BINTABLE", "BITPIX": "8", "NAXIS": "2",
				"NAXIS1": "4", "NAXIS2": "1", "TFIELDS": "2",
				"PCOUNT": "0", "TFORM1": "1J", "TFORM2": "1J",
			}, bigInt32(1, 2)),
			wantErr: true,
		},
		"data too short": {
			hdu:     binHDU(4, 2, "1J", bigInt32(42), nil),
			wantErr: true,
		},
		"invalid TNULL": {
			hdu: binHDUExtra(1, 1, "1B", []byte{42},
				map[string]string{"TNULL": "abc"}),
			wantErr: true,
		},
	}

	for name, tt := range tests {
		t.Run(name, func(t *testing.T) {
			tbl, err := ToTable(tt.hdu)
			if (err != nil) != tt.wantErr {
				t.Fatalf("ToTable() error=%v wantErr=%v", err, tt.wantErr)
			}
			if tt.wantErr {
				return
			}
			if tt.check != nil {
				tt.check(t, tbl)
			}
		})
	}
}

func TestToTable_BinTable(t *testing.T) {
	tests := map[string]struct {
		hdu     HDU
		wantErr bool
		check   func(t *testing.T, tbl *Table)
	}{
		"bin boolean L": {
			hdu: binHDU(1, 3, "1L", []byte{'T', 'F', 'X'}, nil),
			check: func(t *testing.T, tbl *Table) {
				c := tbl.Columns[0].(*TypedColumn[bool])
				if !c.Data[0] || c.Data[1] || !c.Null[2] {
					t.Errorf("bool=%v null=%v", c.Data, c.Null)
				}
			},
		},
		"bin uint8 B": {
			hdu: binHDU(1, 3, "1B", []byte{0, 128, 255}, nil),
			check: func(t *testing.T, tbl *Table) {
				if !slices.Equal(tbl.Columns[0].(*TypedColumn[uint8]).Data, []uint8{0, 128, 255}) {
					t.Error("uint8 mismatch")
				}
			},
		},
		"bin int16 I": {
			hdu: binHDU(2, 3, "1I", bigInt16(0, 256, -32768), nil),
			check: func(t *testing.T, tbl *Table) {
				if !slices.Equal(tbl.Columns[0].(*TypedColumn[int16]).Data, []int16{0, 256, -32768}) {
					t.Error("int16 mismatch")
				}
			},
		},
		"bin int32 J": {
			hdu: binHDU(4, 2, "1J", bigInt32(42, -1), nil),
			check: func(t *testing.T, tbl *Table) {
				if !slices.Equal(tbl.Columns[0].(*TypedColumn[int32]).Data, []int32{42, -1}) {
					t.Error("int32 mismatch")
				}
			},
		},
		"bin int64 K": {
			hdu: binHDU(8, 2, "1K", bigInt64(1, -9999), nil),
			check: func(t *testing.T, tbl *Table) {
				if !slices.Equal(tbl.Columns[0].(*TypedColumn[int64]).Data, []int64{1, -9999}) {
					t.Error("int64 mismatch")
				}
			},
		},
		"bin float32 E": {
			hdu: binHDU(4, 2, "1E", bigFloat32(3.14, -2.5), nil),
			check: func(t *testing.T, tbl *Table) {
				c := tbl.Columns[0].(*TypedColumn[float32])
				if math.Abs(float64(c.Data[0])-3.14) > 0.001 || math.Abs(float64(c.Data[1])+2.5) > 0.001 {
					t.Errorf("float32=%v", c.Data)
				}
			},
		},
		"bin float64 D": {
			hdu: binHDU(8, 2, "1D", bigFloat64(1.5, -0.25), nil),
			check: func(t *testing.T, tbl *Table) {
				c := tbl.Columns[0].(*TypedColumn[float64])
				if math.Abs(c.Data[0]-1.5) > 1e-9 || math.Abs(c.Data[1]+0.25) > 1e-9 {
					t.Errorf("float64=%v", c.Data)
				}
			},
		},
		"bin complex64 C": {
			hdu: binHDU(8, 1, "1C", bigComplex64(complex64(complex(1.5, 2.5))), nil),
			check: func(t *testing.T, tbl *Table) {
				c := tbl.Columns[0].(*TypedColumn[complex64])
				if c.Data[0] != complex64(complex(1.5, 2.5)) {
					t.Errorf("complex64=%v", c.Data[0])
				}
			},
		},
		"bin complex128 M": {
			hdu: binHDU(16, 1, "1M", bigComplex128(complex(1.5, -3.25)), nil),
			check: func(t *testing.T, tbl *Table) {
				if tbl.Columns[0].(*TypedColumn[complex128]).Data[0] != complex(1.5, -3.25) {
					t.Error("complex128 mismatch")
				}
			},
		},
		"bin string A": {
			hdu: binHDU(5, 2, "5A", []byte("ab cdxy z  "), nil),
			check: func(t *testing.T, tbl *Table) {
				if !slices.Equal(tbl.Columns[0].(*TypedColumn[string]).Data, []string{"ab cd", "xy z"}) {
					t.Error("string mismatch")
				}
			},
		},
		"bin bit array X": {
			hdu: binHDU(1, 2, "5X", []byte{0b10100000, 0b01000000}, nil),
			check: func(t *testing.T, tbl *Table) {
				c := tbl.Columns[0].(*TypedColumn[BitArray])
				if c.Data[0].BitCount != 5 || c.Data[0].Bytes[0] != 0b10100000 {
					t.Errorf("BitArray=%+v", c.Data[0])
				}
			},
		},
		"bin multi int16 r=3": {
			hdu: binHDU(6, 2, "3I", bigInt16(1, 2, 3, 4, 5, 6), nil),
			check: func(t *testing.T, tbl *Table) {
				c := tbl.Columns[0].(*TypedColumn[[]int16])
				w := [][]int16{{1, 2, 3}, {4, 5, 6}}
				for i := range w {
					if !slices.Equal(c.Data[i], w[i]) {
						t.Errorf("row %d=%v", i, c.Data[i])
					}
				}
			},
		},
		"bin multi uint8 r=2": {
			hdu: binHDU(2, 2, "2B", []byte{10, 20, 30, 40}, nil),
			check: func(t *testing.T, tbl *Table) {
				c := tbl.Columns[0].(*TypedColumn[[]uint8])
				w := [][]uint8{{10, 20}, {30, 40}}
				for i := range w {
					if !slices.Equal(c.Data[i], w[i]) {
						t.Errorf("row %d=%v", i, c.Data[i])
					}
				}
			},
		},
		// nulls
		"bin null float32 NaN": {
			hdu: binHDU(4, 3, "1E", bigFloat32(1.0, float32(math.NaN()), -2.0), nil),
			check: func(t *testing.T, tbl *Table) {
				c := tbl.Columns[0].(*TypedColumn[float32])
				if !c.Null[1] || c.Null[0] || c.Null[2] {
					t.Errorf("Null=%v want [false true false]", c.Null)
				}
			},
		},
		"bin null float64 NaN": {
			hdu: binHDU(8, 2, "1D", bigFloat64(math.NaN(), 42.0), nil),
			check: func(t *testing.T, tbl *Table) {
				c := tbl.Columns[0].(*TypedColumn[float64])
				if !c.Null[0] || c.Null[1] {
					t.Errorf("Null=%v want [true false]", c.Null)
				}
			},
		},
		"bin null complex64 NaN": {
			hdu: binHDU(8, 1, "1C", bigComplex64(complex(float32(math.NaN()), 1.0)), nil),
			check: func(t *testing.T, tbl *Table) {
				if !tbl.Columns[0].(*TypedColumn[complex64]).Null[0] {
					t.Error("should be null")
				}
			},
		},
		"bin null complex128 NaN": {
			hdu: binHDU(16, 1, "1M", bigComplex128(complex(1.0, math.NaN())), nil),
			check: func(t *testing.T, tbl *Table) {
				if !tbl.Columns[0].(*TypedColumn[complex128]).Null[0] {
					t.Error("should be null")
				}
			},
		},
		"bin TNULL uint8": {
			hdu: binHDUExtra(1, 3, "1B", []byte{99, 42, 99}, map[string]string{"TNULL": "99"}),
			check: func(t *testing.T, tbl *Table) {
				c := tbl.Columns[0].(*TypedColumn[uint8])
				if !c.Null[0] || c.Null[1] || !c.Null[2] || c.Data[1] != 42 {
					t.Errorf("Null=%v Data[1]=%d", c.Null, c.Data[1])
				}
			},
		},
		"bin TNULL int16": {
			hdu: binHDUExtra(2, 2, "1I", bigInt16(-99, 42), map[string]string{"TNULL": "-99"}),
			check: func(t *testing.T, tbl *Table) {
				c := tbl.Columns[0].(*TypedColumn[int16])
				if !c.Null[0] || c.Null[1] {
					t.Errorf("Null=%v", c.Null)
				}
			},
		},
		"bin TNULL int32": {
			hdu: binHDUExtra(4, 2, "1J", bigInt32(0, -1), map[string]string{"TNULL": "-1"}),
			check: func(t *testing.T, tbl *Table) {
				c := tbl.Columns[0].(*TypedColumn[int32])
				if c.Null[0] || !c.Null[1] {
					t.Errorf("Null=%v", c.Null)
				}
			},
		},
		"bin TNULL int64": {
			hdu: binHDUExtra(8, 2, "1K", bigInt64(999, 999), map[string]string{"TNULL": "999"}),
			check: func(t *testing.T, tbl *Table) {
				c := tbl.Columns[0].(*TypedColumn[int64])
				if !c.Null[0] || !c.Null[1] {
					t.Errorf("Null=%v", c.Null)
				}
			},
		},
		"bin empty TNULL": {
			hdu: binHDUExtra(1, 2, "1B", []byte{42, 99}, map[string]string{"TNULL": ""}),
			check: func(t *testing.T, tbl *Table) {
				c := tbl.Columns[0].(*TypedColumn[uint8])
				if c.Null[0] || c.Null[1] {
					t.Errorf("no nulls: %v", c.Null)
				}
			},
		},
		// var length
		"bin var P uint8": {
			hdu: binVarHDU(1, false, 'B', [][]byte{{10, 20, 30}}),
			check: func(t *testing.T, tbl *Table) {
				if !slices.Equal(tbl.Columns[0].(*TypedColumn[[]uint8]).Data[0], []uint8{10, 20, 30}) {
					t.Error("heap uint8 mismatch")
				}
			},
		},
		"bin var P int16": {
			hdu: binVarHDU(2, false, 'I', [][]byte{bigInt16(1, -2)}),
			check: func(t *testing.T, tbl *Table) {
				if !slices.Equal(tbl.Columns[0].(*TypedColumn[[]int16]).Data[0], []int16{1, -2}) {
					t.Error("heap int16 mismatch")
				}
			},
		},
		"bin var Q float64": {
			hdu: binVarHDU(8, true, 'D', [][]byte{bigFloat64(1.5), bigFloat64(-2.5, 3.0)}),
			check: func(t *testing.T, tbl *Table) {
				c := tbl.Columns[0].(*TypedColumn[[]float64])
				if len(c.Data[0]) != 1 || math.Abs(c.Data[0][0]-1.5) > 1e-9 {
					t.Errorf("row0=%v", c.Data[0])
				}
				if len(c.Data[1]) != 2 || math.Abs(c.Data[1][1]-3.0) > 1e-9 {
					t.Errorf("row1=%v", c.Data[1])
				}
			},
		},
		"bin var P bool": {
			hdu: binVarHDU(1, false, 'L', [][]byte{{'T', 'F', 'T'}}),
			check: func(t *testing.T, tbl *Table) {
				if !slices.Equal(tbl.Columns[0].(*TypedColumn[[]bool]).Data[0], []bool{true, false, true}) {
					t.Error("heap bool mismatch")
				}
			},
		},
		"bin var repeat>1 error": {
			hdu:     binHDUExtra(8, 1, "2PB", make([]byte, 8), nil),
			wantErr: true,
		},
	}

	for name, tt := range tests {
		t.Run(name, func(t *testing.T) {
			tbl, err := ToTable(tt.hdu)
			if (err != nil) != tt.wantErr {
				t.Fatalf("ToTable() error=%v wantErr=%v", err, tt.wantErr)
			}
			if tt.wantErr {
				return
			}
			if tt.check != nil {
				tt.check(t, tbl)
			}
		})
	}
}

func TestGetColumn(t *testing.T) {
	rows := slices.Concat(bigInt32(1), bigFloat64(3.0), bigInt32(2), bigFloat64(4.0))
	tbl, _ := ToTable(binHDUExtra(12, 2, "1J,1D", rows,
		map[string]string{"TTYPE1": "ALPHA", "TTYPE2": "BETA"}))

	t.Run("get int32", func(t *testing.T) {
		data, err := GetColumn[int32](tbl, "ALPHA")
		if err != nil || !slices.Equal(data, []int32{1, 2}) {
			t.Errorf("GetColumn ALPHA: err=%v data=%v", err, data)
		}
	})
	t.Run("get float64", func(t *testing.T) {
		data, err := GetColumn[float64](tbl, "BETA")
		if err != nil || !slices.Equal(data, []float64{3.0, 4.0}) {
			t.Errorf("GetColumn BETA: err=%v data=%v", err, data)
		}
	})
	t.Run("missing", func(t *testing.T) {
		if _, err := GetColumn[int32](tbl, "NOPE"); err == nil {
			t.Error("should error")
		}
	})
	t.Run("wrong type", func(t *testing.T) {
		if _, err := GetColumn[float64](tbl, "ALPHA"); err == nil {
			t.Error("should error")
		}
	})
}

func TestTypedColumn(t *testing.T) {
	meta := ColumnMeta{Index: 2, Name: "FOO", Format: "1J", Unit: "m", Dim: []int{2, 3}, Scale: 2.0, Zero: 10.0, NullVal: "-99"}
	col := &TypedColumn[int32]{meta: meta, Data: []int32{1, 2, 3}}

	t.Run("Meta", func(t *testing.T) {
		m := col.Meta()
		if m.Index != 2 || m.Name != "FOO" || m.Format != "1J" || m.Unit != "m" || !slices.Equal(m.Dim, []int{2, 3}) || m.Scale != 2.0 || m.Zero != 10.0 || m.NullVal != "-99" {
			t.Errorf("Meta=%+v", m)
		}
	})
	t.Run("Len", func(t *testing.T) {
		if col.Len() != 3 {
			t.Errorf("Len=%d", col.Len())
		}
	})
	t.Run("GetAny value", func(t *testing.T) {
		if col.GetAny(0) != int32(1) {
			t.Errorf("GetAny(0)=%v", col.GetAny(0))
		}
	})
	t.Run("GetAny nil", func(t *testing.T) {
		nc := &TypedColumn[float64]{Data: []float64{1.0, 2.0}, Null: []bool{true, false}}
		if nc.GetAny(0) != nil {
			t.Errorf("GetAny(0)=%v want nil", nc.GetAny(0))
		}
		if nc.GetAny(1) != 2.0 {
			t.Errorf("GetAny(1)=%v", nc.GetAny(1))
		}
	})
	t.Run("GetAny no Null", func(t *testing.T) {
		nc := &TypedColumn[string]{Data: []string{"hello"}}
		if nc.GetAny(0) != "hello" {
			t.Errorf("GetAny(0)=%v", nc.GetAny(0))
		}
	})
}

func TestTypedColumnSort(t *testing.T) {
	cmpBool := func(a, b any) int {
		x, y := a.(bool), b.(bool)
		switch {
		case x == y:
			return 0
		case !x:
			return -1
		}
		return 1
	}

	cmpFirst := func(a, b any) int {
		return cmp.Compare(a.([]int32)[0], b.([]int32)[0])
	}

	nullsFirst := func(a, b any) int {
		switch {
		case a == nil && b == nil:
			return 0
		case a == nil:
			return -1
		case b == nil:
			return 1
		}
		return cmp.Compare(a.(int64), b.(int64))
	}

	sawNil := false
	nullSpy := func(a, b any) int {
		if a == nil || b == nil {
			sawNil = true
		}
		return nullsLastCmp[int64](false)(a, b)
	}

	tests := map[string]struct {
		col   Column
		cmp   func(a, b any) int
		check func(t *testing.T, got Column)
	}{
		"nil cmp returns nil": {
			col: &TypedColumn[int64]{Data: []int64{2, 1}},
			cmp: nil,
			check: func(t *testing.T, got Column) {
				if got != nil {
					t.Errorf("Sort(nil)=%v want nil", got)
				}
			},
		},
		"int64 ascending": {
			col: &TypedColumn[int64]{Data: []int64{3, -7, 0, 3}},
			cmp: nullsLastCmp[int64](false),
			check: func(t *testing.T, got Column) {
				if want := []int64{-7, 0, 3, 3}; !slices.Equal(sortedAs[int64](t, got).Data, want) {
					t.Errorf("Data=%v want %v", sortedAs[int64](t, got).Data, want)
				}
			},
		},
		"int64 descending": {
			col: &TypedColumn[int64]{Data: []int64{3, -7, 0, 3}},
			cmp: nullsLastCmp[int64](true),
			check: func(t *testing.T, got Column) {
				if want := []int64{3, 3, 0, -7}; !slices.Equal(sortedAs[int64](t, got).Data, want) {
					t.Errorf("Data=%v want %v", sortedAs[int64](t, got).Data, want)
				}
			},
		},
		"float64 ascending": {
			col: &TypedColumn[float64]{Data: []float64{2.5, -1.0, 0, 1e-3}},
			cmp: nullsLastCmp[float64](false),
			check: func(t *testing.T, got Column) {
				if want := []float64{-1.0, 0, 1e-3, 2.5}; !slices.Equal(sortedAs[float64](t, got).Data, want) {
					t.Errorf("Data=%v want %v", sortedAs[float64](t, got).Data, want)
				}
			},
		},
		"string ascending": {
			col: &TypedColumn[string]{Data: []string{"b", "a", "c"}},
			cmp: nullsLastCmp[string](false),
			check: func(t *testing.T, got Column) {
				if want := []string{"a", "b", "c"}; !slices.Equal(sortedAs[string](t, got).Data, want) {
					t.Errorf("Data=%v want %v", sortedAs[string](t, got).Data, want)
				}
			},
		},
		"bool false before true": {
			col: &TypedColumn[bool]{Data: []bool{true, false, true, false}},
			cmp: cmpBool,
			check: func(t *testing.T, got Column) {
				if want := []bool{false, false, true, true}; !slices.Equal(sortedAs[bool](t, got).Data, want) {
					t.Errorf("Data=%v want %v", sortedAs[bool](t, got).Data, want)
				}
			},
		},
		"multi-value column by first element": {
			col: &TypedColumn[[]int32]{Data: [][]int32{{3, 0}, {1, 9}, {2, 5}}},
			cmp: cmpFirst,
			check: func(t *testing.T, got Column) {
				want := [][]int32{{1, 9}, {2, 5}, {3, 0}}
				if !reflect.DeepEqual(sortedAs[[]int32](t, got).Data, want) {
					t.Errorf("Data=%v want %v", sortedAs[[]int32](t, got).Data, want)
				}
			},
		},
		"empty column": {
			col: &TypedColumn[int64]{Data: []int64{}},
			cmp: nullsLastCmp[int64](false),
			check: func(t *testing.T, got Column) {
				if n := got.Len(); n != 0 {
					t.Errorf("Len=%d want 0", n)
				}
			},
		},
		"single row": {
			col: &TypedColumn[int64]{Data: []int64{42}},
			cmp: nullsLastCmp[int64](false),
			check: func(t *testing.T, got Column) {
				if want := []int64{42}; !slices.Equal(sortedAs[int64](t, got).Data, want) {
					t.Errorf("Data=%v want %v", sortedAs[int64](t, got).Data, want)
				}
			},
		},
		"nulls move with their values": {
			col: &TypedColumn[int64]{
				Data: []int64{3, 0, 1, 2},
				Null: []bool{false, true, false, false},
			},
			cmp: nullsLastCmp[int64](false),
			check: func(t *testing.T, got Column) {
				tc := sortedAs[int64](t, got)
				if want := []int64{1, 2, 3, 0}; !slices.Equal(tc.Data, want) {
					t.Errorf("Data=%v want %v", tc.Data, want)
				}
				if want := []bool{false, false, false, true}; !slices.Equal(tc.Null, want) {
					t.Errorf("Null=%v want %v", tc.Null, want)
				}
				if tc.GetAny(3) != nil {
					t.Errorf("GetAny(3)=%v want nil", tc.GetAny(3))
				}
			},
		},
		"nulls placed by cmp": {
			col: &TypedColumn[int64]{
				Data: []int64{3, 0, 1, 2},
				Null: []bool{false, true, false, false},
			},
			cmp: nullsFirst,
			check: func(t *testing.T, got Column) {
				tc := sortedAs[int64](t, got)
				if want := []int64{0, 1, 2, 3}; !slices.Equal(tc.Data, want) {
					t.Errorf("Data=%v want %v", tc.Data, want)
				}
				if want := []bool{true, false, false, false}; !slices.Equal(tc.Null, want) {
					t.Errorf("Null=%v want %v", tc.Null, want)
				}
			},
		},
		"all null": {
			col: &TypedColumn[int64]{
				Data: []int64{7, 8},
				Null: []bool{true, true},
			},
			cmp: nullsLastCmp[int64](false),
			check: func(t *testing.T, got Column) {
				if n := got.Len(); n != 2 {
					t.Errorf("Len=%d want 2", n)
				}
				tc := sortedAs[int64](t, got)
				for r := range tc.Len() {
					if tc.GetAny(r) != nil {
						t.Errorf("GetAny(%d)=%v want nil", r, tc.GetAny(r))
					}
				}
			},
		},
		"nil Null stays nil": {
			col: &TypedColumn[string]{Data: []string{"b", "a"}},
			cmp: nullsLastCmp[string](false),
			check: func(t *testing.T, got Column) {
				if tc := sortedAs[string](t, got); tc.Null != nil {
					t.Errorf("Null=%v want nil", tc.Null)
				}
			},
		},
		"result is independent": {
			col: &TypedColumn[int64]{
				Data: []int64{2, 1},
				Null: []bool{false, true},
				meta: ColumnMeta{Name: "FOO", Dim: []int{2, 3}},
			},
			cmp: nullsLastCmp[int64](false),
			check: func(t *testing.T, got Column) {
				tc := sortedAs[int64](t, got)
				tc.Data[0] = 100
				tc.Null[0] = true
				tc.Meta().Dim[0] = 9
			},
		},
		"meta preserved": {
			col: &TypedColumn[int64]{
				meta: ColumnMeta{
					Index: 2, Name: "FOO", Format: "1J", Unit: "m", Dim: []int{2, 3},
					Scale: 2.0, Zero: 10.0, NullVal: "-99", AsciiCol: 5,
				},
				Data: []int64{2, 1},
			},
			cmp: nullsLastCmp[int64](false),
			check: func(t *testing.T, got Column) {
				want := ColumnMeta{
					Index: 2, Name: "FOO", Format: "1J", Unit: "m", Dim: []int{2, 3},
					Scale: 2.0, Zero: 10.0, NullVal: "-99", AsciiCol: 5,
				}
				if m := got.Meta(); !reflect.DeepEqual(m, want) {
					t.Errorf("Meta=%+v want %+v", m, want)
				}
			},
		},
		"cmp receives nil for null": {
			col: &TypedColumn[int64]{
				Data: []int64{5, 0, 1},
				Null: []bool{false, true, false},
			},
			cmp: nullSpy,
			check: func(t *testing.T, got Column) {
				if !sawNil {
					t.Error("cmp was never called with nil")
				}

				if want := []int64{1, 5, 0}; !slices.Equal(sortedAs[int64](t, got).Data, want) {
					t.Errorf("Data=%v want %v", sortedAs[int64](t, got).Data, want)
				}
			},
		},
		"original unchanged": {
			col: &TypedColumn[int64]{
				Data: []int64{3, 0, 1},
				Null: []bool{false, true, false},
			},
			cmp: nullsLastCmp[int64](false),
		},
		"sorting sorted result is idempotent": {
			col: &TypedColumn[int64]{
				Data: []int64{3, 0, 1, 2},
				Null: []bool{false, true, false, false},
			},
			cmp: nullsLastCmp[int64](false),
			check: func(t *testing.T, got Column) {
				once := sortedAs[int64](t, got)
				twice := sortedAs[int64](t, got.Sort(nullsLastCmp[int64](false)))

				if !slices.Equal(once.Data, twice.Data) || !slices.Equal(once.Null, twice.Null) {
					t.Errorf("twice Data=%v Null=%v, once Data=%v Null=%v",
						twice.Data,
						twice.Null,
						once.Data,
						once.Null,
					)
				}
			},
		},
	}

	snapshot := func(c Column) []any {
		vals := make([]any, c.Len())
		for r := range vals {
			vals[r] = c.GetAny(r)
		}

		return vals
	}

	for name, tt := range tests {
		t.Run(name, func(t *testing.T) {
			wantVals := snapshot(tt.col)
			wantMeta := tt.col.Meta()
			wantMeta.Dim = slices.Clone(wantMeta.Dim)

			got := tt.col.Sort(tt.cmp)
			if tt.check != nil {
				tt.check(t, got)
			}

			if gotVals := snapshot(tt.col); !reflect.DeepEqual(gotVals, wantVals) {
				t.Errorf("source values=%v want %v", gotVals, wantVals)
			}

			if m := tt.col.Meta(); !reflect.DeepEqual(m, wantMeta) {
				t.Errorf("source Meta=%+v want %+v", m, wantMeta)
			}
		})
	}
}

func TestFilterRows(t *testing.T) {
	tests := map[string]struct {
		hdu    HDU
		column string
		fn     func(val any) bool
		check  func(t *testing.T, tbl *Table)
	}{
		// basic filtering
		"keeps rows where fn returns true": {
			hdu: binHDUExtra(4, 4, "1J",
				bigInt32(1, 2, 3, 4),
				map[string]string{"TTYPE1": "VAL"},
			),
			column: "VAL",
			fn:     func(val any) bool { return val.(int32) > 2 },
			check: func(t *testing.T, tbl *Table) {
				wantRowCount(t, tbl, 2)
				wantColumn(t, tbl, "VAL", []int32{3, 4})
			},
		},
		"removes rows where fn returns false": {
			hdu: binHDUExtra(4, 4, "1J",
				bigInt32(1, 2, 3, 4),
				map[string]string{"TTYPE1": "VAL"},
			),
			column: "VAL",
			fn:     func(val any) bool { return val.(int32)%2 == 0 },
			check: func(t *testing.T, tbl *Table) {
				wantRowCount(t, tbl, 2)
				wantColumn(t, tbl, "VAL", []int32{2, 4})
			},
		},
		"all rows kept when fn always true": {
			hdu: binHDUExtra(4, 4, "1J",
				bigInt32(1, 2, 3, 4),
				map[string]string{"TTYPE1": "VAL"},
			),
			column: "VAL",
			fn:     func(val any) bool { return true },
			check: func(t *testing.T, tbl *Table) {
				wantRowCount(t, tbl, 4)
				wantColumn(t, tbl, "VAL", []int32{1, 2, 3, 4})
			},
		},
		"all rows removed when fn always false": {
			hdu: binHDUExtra(4, 4, "1J",
				bigInt32(1, 2, 3, 4),
				map[string]string{"TTYPE1": "VAL"},
			),
			column: "VAL",
			fn:     func(val any) bool { return false },
			check: func(t *testing.T, tbl *Table) {
				wantRowCount(t, tbl, 0)
				wantColumn(t, tbl, "VAL", []int32{})
			},
		},
		"keeps relative order": {
			hdu: binHDUExtra(4, 5, "1J",
				bigInt32(5, 1, 4, 2, 3),
				map[string]string{"TTYPE1": "VAL"},
			),
			column: "VAL",
			fn:     func(val any) bool { return val.(int32) >= 2 },
			check: func(t *testing.T, tbl *Table) {
				wantRowCount(t, tbl, 4)
				wantColumn(t, tbl, "VAL", []int32{5, 4, 2, 3})
			},
		},
		"zero rows table": {
			hdu: binHDUExtra(4, 0, "1J",
				nil,
				map[string]string{"TTYPE1": "VAL"},
			),
			column: "VAL",
			fn:     func(val any) bool { return false },
			check: func(t *testing.T, tbl *Table) {
				wantRowCount(t, tbl, 0)
			},
		},
		// multiple columns
		"all columns keep row alignment": {
			hdu: binHDUExtra(12, 3, "1J,1D",
				slices.Concat(
					bigInt32(1),
					bigFloat64(10.0),
					bigInt32(2),
					bigFloat64(20.0),
					bigInt32(3),
					bigFloat64(30.0),
				),
				map[string]string{"TTYPE1": "ALPHA", "TTYPE2": "BETA"}),
			column: "ALPHA",
			fn:     func(val any) bool { return val.(int32) > 1 },
			check: func(t *testing.T, tbl *Table) {
				wantRowCount(t, tbl, 2)
				wantColumn(t, tbl, "ALPHA", []int32{2, 3})
				wantColumn(t, tbl, "BETA", []float64{20.0, 30.0})
			},
		},
		"multi-value column moves with row": {
			hdu: binHDUExtra(6, 3, "2B,1J",
				slices.Concat(
					[]byte{1, 2},
					bigInt32(100),
					[]byte{3, 4},
					bigInt32(200),
					[]byte{5, 6},
					bigInt32(300),
				),
				map[string]string{"TTYPE1": "VEC", "TTYPE2": "ID"}),
			column: "ID",
			fn:     func(val any) bool { return val.(int32) >= 200 },
			check: func(t *testing.T, tbl *Table) {
				wantRowCount(t, tbl, 2)
				wantColumn(t, tbl, "ID", []int32{200, 300})
				vec := tbl.Columns[0].(*TypedColumn[[]uint8]).Data
				if len(vec) != 2 || !slices.Equal(vec[0], []uint8{3, 4}) || !slices.Equal(vec[1], []uint8{5, 6}) {
					t.Errorf("VEC=%v", vec)
				}
			},
		},
		"string column keeps row alignment": {
			hdu: binHDUExtra(
				5,
				3,
				"5A",
				[]byte("abc  de   fgh  "),
				map[string]string{"TTYPE1": "NAME"},
			),
			column: "NAME",
			fn:     func(val any) bool { return val.(string) != "de" },
			check: func(t *testing.T, tbl *Table) {
				wantRowCount(t, tbl, 2)
				wantColumn(t, tbl, "NAME", []string{"abc", "fgh"})
			},
		},
		"bit array column keeps row alignment": {
			hdu: binHDUExtra(
				1,
				2,
				"5X",
				[]byte{0b10100000, 0b01000000},
				map[string]string{"TTYPE1": "FLAGS"},
			),
			column: "FLAGS",
			fn:     func(val any) bool { return val.(BitArray).Bytes[0]&0x80 != 0 },
			check: func(t *testing.T, tbl *Table) {
				wantRowCount(t, tbl, 1)
				c := tbl.Columns[0].(*TypedColumn[BitArray]).Data
				if len(c) != 1 || c[0].BitCount != 5 || c[0].Bytes[0] != 0b10100000 {
					t.Errorf("FLAGS=%+v", c)
				}
			},
		},
		"variable-length column keeps row alignment": {
			hdu: namedHDU(binVarHDU(
				1,
				false,
				'B',
				[][]byte{{10, 20, 30}, {40}, {50, 60}},
			), "VEC"),
			column: "VEC",
			fn:     func(val any) bool { return len(val.([]uint8)) > 1 },
			check: func(t *testing.T, tbl *Table) {
				wantRowCount(t, tbl, 2)
				vec := tbl.Columns[0].(*TypedColumn[[]uint8]).Data
				if len(vec) != 2 || !slices.Equal(vec[0], []uint8{10, 20, 30}) || !slices.Equal(vec[1], []uint8{50, 60}) {
					t.Errorf("VEC=%v", vec)
				}
			},
		},
		"duplicate column name uses last column": {
			hdu: binHDUExtra(8, 3, "1J,1J",
				slices.Concat(bigInt32(1, 10), bigInt32(2, 20), bigInt32(3, 30)),
				map[string]string{"TTYPE1": "X", "TTYPE2": "X"}),
			column: "X",
			fn:     func(val any) bool { return val.(int32) > 15 },
			check: func(t *testing.T, tbl *Table) {
				wantRowCount(t, tbl, 2)
				wantColumn(t, tbl, "X", []int32{20, 30})
				first := tbl.Columns[0].(*TypedColumn[int32]).Data
				if !slices.Equal(first, []int32{2, 3}) {
					t.Errorf("first column=%v", first)
				}
			},
		},
		// null values
		"ascii null passed to fn as nil": {
			hdu: asciiTableHDUExtra(5, 3, []asciiColSpec{
				{form: "I5", bcol: 1, values: []string{"  42 ", "     ", "  0  "}},
			}, map[int]map[string]string{1: {"TTYPE": "VAL"}}),
			column: "VAL",
			fn:     func(val any) bool { return val == nil },
			check: func(t *testing.T, tbl *Table) {
				wantRowCount(t, tbl, 1)
				c := tbl.Columns[0].(*TypedColumn[int64])
				if len(c.Null) != 1 || !c.Null[0] {
					t.Errorf("Null=%v want [true]", c.Null)
				}
			},
		},
		"binary TNULL removed when fn rejects nil": {
			hdu: binHDUExtra(
				1,
				3,
				"1B",
				[]byte{99, 42, 99},
				map[string]string{"TNULL": "99", "TTYPE1": "VAL"},
			),
			column: "VAL",
			fn:     func(val any) bool { return val != nil },
			check: func(t *testing.T, tbl *Table) {
				wantRowCount(t, tbl, 1)
				wantColumn(t, tbl, "VAL", []uint8{42})
			},
		},
		"NaN float removed when fn rejects nil": {
			hdu: binHDUExtra(4, 3, "1E",
				bigFloat32(1.0, float32(math.NaN()), -2.0),
				map[string]string{"TTYPE1": "VAL"},
			),
			column: "VAL",
			fn:     func(val any) bool { return val != nil && val.(float32) > 0 },
			check: func(t *testing.T, tbl *Table) {
				wantRowCount(t, tbl, 1)
				wantColumn(t, tbl, "VAL", []float32{1.0})
			},
		},
		"fn keeps only null rows": {
			hdu: binHDUExtra(8, 3, "1D",
				bigFloat64(math.NaN(), 42.0, math.NaN()),
				map[string]string{"TTYPE1": "VAL"},
			),
			column: "VAL",
			fn:     func(val any) bool { return val == nil },
			check: func(t *testing.T, tbl *Table) {
				wantRowCount(t, tbl, 2)
				c := tbl.Columns[0].(*TypedColumn[float64])
				if len(c.Null) != 2 || !c.Null[0] || !c.Null[1] {
					t.Errorf("Null=%v want [true true]", c.Null)
				}
			},
		},
		"null flags move with rows": {
			hdu: binHDUExtra(4, 3, "1J",
				bigInt32(0, 5, 7),
				map[string]string{"TNULL": "0", "TTYPE1": "VAL"},
			),
			column: "VAL",
			fn:     func(val any) bool { return val == nil || val.(int32) == 7 },
			check: func(t *testing.T, tbl *Table) {
				wantRowCount(t, tbl, 2)
				c := tbl.Columns[0].(*TypedColumn[int32])
				if len(c.Null) != 2 || !c.Null[0] || c.Null[1] || c.Data[1] != 7 {
					t.Errorf("Null=%v Data=%v", c.Null, c.Data)
				}
			},
		},
		"column without Null keeps all rows": {
			hdu: binHDUExtra(5, 2, "5A",
				[]byte("ab   cd   "),
				map[string]string{"TTYPE1": "NAME"},
			),
			column: "NAME",
			fn:     func(val any) bool { return val != nil },
			check: func(t *testing.T, tbl *Table) {
				wantRowCount(t, tbl, 2)
				wantColumn(t, tbl, "NAME", []string{"ab", "cd"})
			},
		},
		// column types
		"ascii int column": {
			hdu: asciiTableHDUExtra(5, 3,
				[]asciiColSpec{{form: "I5", bcol: 1, values: []string{"  42 ", "  -7 ", "  0  "}}},
				map[int]map[string]string{1: {"TTYPE": "VAL"}},
			),
			column: "VAL",
			fn:     func(val any) bool { return val.(int64) > 0 },
			check: func(t *testing.T, tbl *Table) {
				wantRowCount(t, tbl, 1)
				wantColumn(t, tbl, "VAL", []int64{42})
			},
		},
		"int16 column": {
			hdu: binHDUExtra(2, 3, "1I",
				bigInt16(1, 2, 3),
				map[string]string{"TTYPE1": "VAL"},
			),
			column: "VAL",
			fn:     func(val any) bool { return val.(int16) != 2 },
			check: func(t *testing.T, tbl *Table) {
				wantRowCount(t, tbl, 2)
				wantColumn(t, tbl, "VAL", []int16{1, 3})
			},
		},
		"bool column": {
			hdu: binHDUExtra(1, 3, "1L",
				[]byte{'T', 'F', 'T'},
				map[string]string{"TTYPE1": "VAL"},
			),
			column: "VAL",
			fn:     func(val any) bool { return val.(bool) },
			check: func(t *testing.T, tbl *Table) {
				wantRowCount(t, tbl, 2)
				wantColumn(t, tbl, "VAL", []bool{true, true})
			},
		},
		// single row
		"single row kept": {
			hdu: binHDUExtra(4, 1, "1J",
				bigInt32(9),
				map[string]string{"TTYPE1": "VAL"},
			),
			column: "VAL",
			fn:     func(val any) bool { return true },
			check: func(t *testing.T, tbl *Table) {
				wantRowCount(t, tbl, 1)
				wantColumn(t, tbl, "VAL", []int32{9})
			},
		},
		"single row removed": {
			hdu: binHDUExtra(4, 1, "1J",
				bigInt32(9),
				map[string]string{"TTYPE1": "VAL"},
			),
			column: "VAL",
			fn:     func(val any) bool { return false },
			check: func(t *testing.T, tbl *Table) {
				wantRowCount(t, tbl, 0)
			},
		},
		// no-op
		"nil fn is noop": {
			hdu: binHDUExtra(4, 4, "1J",
				bigInt32(1, 2, 3, 4),
				map[string]string{"TTYPE1": "VAL"},
			),
			column: "VAL",
			fn:     nil,
			check: func(t *testing.T, tbl *Table) {
				wantRowCount(t, tbl, 4)
				wantColumn(t, tbl, "VAL", []int32{1, 2, 3, 4})
			},
		},
		"missing column is noop": {
			hdu: binHDUExtra(4, 4, "1J",
				bigInt32(1, 2, 3, 4),
				map[string]string{"TTYPE1": "VAL"},
			),
			column: "NOPE",
			fn:     func(val any) bool { return false },
			check: func(t *testing.T, tbl *Table) {
				wantRowCount(t, tbl, 4)
				wantColumn(t, tbl, "VAL", []int32{1, 2, 3, 4})
			},
		},
		"empty column name is noop": {
			hdu:    binHDUExtra(4, 2, "1J", bigInt32(1, 2), nil),
			column: "",
			fn:     func(val any) bool { return false },
			check: func(t *testing.T, tbl *Table) {
				wantRowCount(t, tbl, 2)
			},
		},
	}

	for name, tt := range tests {
		t.Run(name, func(t *testing.T) {
			tbl, err := ToTable(tt.hdu)
			if err != nil {
				t.Fatalf("ToTable() error=%v", err)
			}

			tbl.FilterRows(tt.column, tt.fn)
			if tt.check != nil {
				tt.check(t, tbl)
			}
		})
	}
}

func TestFilterRowsCalls(t *testing.T) {
	t.Run("fn called once per row in order", func(t *testing.T) {
		tbl, err := ToTable(binHDUExtra(4, 4, "1J",
			bigInt32(1, 2, 3, 4),
			map[string]string{"TTYPE1": "VAL"},
		))
		if err != nil {
			t.Fatal(err)
		}

		var seen []any
		tbl.FilterRows("VAL", func(val any) bool {
			seen = append(seen, val)
			return true
		})

		if !slices.Equal(seen, []any{int32(1), int32(2), int32(3), int32(4)}) {
			t.Errorf("fn values=%v", seen)
		}
	})

	t.Run("fn reads only the given column", func(t *testing.T) {
		tbl, err := ToTable(binHDUExtra(12, 2, "1J,1D",
			slices.Concat(
				bigInt32(1),
				bigFloat64(3.0),
				bigInt32(2),
				bigFloat64(4.0),
			),
			map[string]string{"TTYPE1": "ALPHA", "TTYPE2": "BETA"}))
		if err != nil {
			t.Fatal(err)
		}

		var seen []any
		tbl.FilterRows("ALPHA", func(val any) bool {
			seen = append(seen, val)
			return true
		})

		if !slices.Equal(seen, []any{int32(1), int32(2)}) {
			t.Errorf("fn values=%v", seen)
		}
	})

	t.Run("sequential calls equal conjunction", func(t *testing.T) {
		newTbl := func() *Table {
			tbl, err := ToTable(binHDUExtra(4, 6, "1J",
				bigInt32(1, 2, 3, 4, 5, 6),
				map[string]string{"TTYPE1": "VAL"},
			))
			if err != nil {
				t.Fatal(err)
			}

			return tbl
		}
		isEven := func(val any) bool { return val.(int32)%2 == 0 }
		greaterThan2 := func(val any) bool { return val.(int32) > 2 }

		seq := newTbl()
		seq.FilterRows("VAL", isEven)
		seq.FilterRows("VAL", greaterThan2)

		both := newTbl()
		both.FilterRows("VAL", func(val any) bool { return isEven(val) && greaterThan2(val) })

		wantRowCount(t, seq, 2)
		wantColumn(t, seq, "VAL", []int32{4, 6})
		wantRowCount(t, both, 2)
		wantColumn(t, both, "VAL", []int32{4, 6})
	})
}

func TestForEachRow(t *testing.T) {
	tests := map[string]struct {
		hdu   HDU
		nilFn bool
		// limit stops iteration (fn returns false) after limit calls.
		// 0 means no early stop.
		limit int
		want  []rowCall
	}{
		"calls every row in order": {
			hdu: binHDUExtra(12, 2, "1J,1D",
				slices.Concat(
					bigInt32(1),
					bigFloat64(1.5),
					bigInt32(2),
					bigFloat64(2.5),
				),
				map[string]string{"TTYPE1": "ALPHA", "TTYPE2": "BETA"},
			),
			want: []rowCall{
				{ix: 0, vals: []any{int32(1), 1.5}},
				{ix: 1, vals: []any{int32(2), 2.5}},
			},
		},
		"null values passed as nil": {
			hdu: binHDUExtra(4, 3, "1J",
				bigInt32(0, 5, 7),
				map[string]string{"TNULL": "0"},
			),
			want: []rowCall{
				{ix: 0, vals: []any{nil}},
				{ix: 1, vals: []any{int32(5)}},
				{ix: 2, vals: []any{int32(7)}},
			},
		},
		"multi-value column": {
			hdu: binHDUExtra(6, 2, "2B,1J",
				slices.Concat(
					[]byte{1, 2},
					bigInt32(100),
					[]byte{3, 4},
					bigInt32(200),
				),
				nil,
			),
			want: []rowCall{
				{ix: 0, vals: []any{[]uint8{1, 2}, int32(100)}},
				{ix: 1, vals: []any{[]uint8{3, 4}, int32(200)}},
			},
		},
		"string column": {
			hdu: binHDUExtra(5, 2, "5A",
				[]byte("ab   cd   "),
				map[string]string{"TTYPE1": "NAME"},
			),
			want: []rowCall{
				{ix: 0, vals: []any{"ab"}},
				{ix: 1, vals: []any{"cd"}},
			},
		},
		"zero rows table": {
			hdu:  binHDUExtra(4, 0, "1J", nil, nil),
			want: nil,
		},
		"zero columns table": {
			hdu: newHDU(Headers{
				"XTENSION": "BINTABLE", "BITPIX": "8", "NAXIS": "2",
				"NAXIS1": "2", "NAXIS2": "2", "TFIELDS": "0", "PCOUNT": "0",
			}, []byte{0, 0, 0, 0}),
			want: []rowCall{
				{ix: 0, vals: []any{}},
				{ix: 1, vals: []any{}},
			},
		},
		"stop after first row": {
			hdu: binHDUExtra(4, 4, "1J",
				bigInt32(1, 2, 3, 4),
				map[string]string{"TTYPE1": "VAL"},
			),
			limit: 1,
			want: []rowCall{
				{ix: 0, vals: []any{int32(1)}},
			},
		},
		"stop after second row": {
			hdu: binHDUExtra(4, 4, "1J",
				bigInt32(1, 2, 3, 4),
				map[string]string{"TTYPE1": "VAL"},
			),
			limit: 2,
			want: []rowCall{
				{ix: 0, vals: []any{int32(1)}},
				{ix: 1, vals: []any{int32(2)}},
			},
		},
		"nil fn is noop": {
			hdu: binHDUExtra(4, 4, "1J",
				bigInt32(1, 2, 3, 4),
				map[string]string{"TTYPE1": "VAL"},
			),
			nilFn: true,
			want:  nil,
		},
	}

	for name, tt := range tests {
		t.Run(name, func(t *testing.T) {
			tbl, err := ToTable(tt.hdu)
			if err != nil {
				t.Fatalf("ToTable() error=%v", err)
			}

			var got []rowCall
			var fn func(rowIx int, vals []any) bool

			if !tt.nilFn {
				fn = func(rowIx int, vals []any) bool {
					got = append(got, rowCall{ix: rowIx, vals: vals})
					return tt.limit == 0 || len(got) < tt.limit
				}
			}

			tbl.ForEachRow(fn)

			if !reflect.DeepEqual(got, tt.want) {
				t.Errorf("ForEachRow calls=%+v want %+v", got, tt.want)
			}
		})
	}
}

func TestParseDim(t *testing.T) {
	tests := map[string]struct {
		s       string
		want    []int
		wantErr bool
	}{
		"empty":         {s: "", want: nil},
		"(2,3)":         {s: "(2,3)", want: []int{2, 3}},
		"(10)":          {s: "(10)", want: []int{10}},
		"no parens":     {s: "2,3", wantErr: true},
		"non numeric":   {s: "(a,3)", wantErr: true},
		"zero":          {s: "(0,3)", wantErr: true},
		"negative":      {s: "(-1,3)", wantErr: true},
		"spaces around": {s: "  (2 , 3)  ", want: []int{2, 3}},
	}
	for name, tt := range tests {
		t.Run(name, func(t *testing.T) {
			got, err := parseDim(tt.s)

			if (err != nil) != tt.wantErr {
				t.Fatalf("parseDim err=%v wantErr=%v", err, tt.wantErr)
			}

			if !slices.Equal(got, tt.want) {
				t.Errorf("parseDim=%v want=%v", got, tt.want)
			}
		})
	}
}

func TestParseAsciiFormat(t *testing.T) {
	tests := map[string]struct {
		s       string
		want    byte
		width   int
		wantErr bool
	}{
		"A10":         {s: "A10", want: 'A', width: 10},
		"I5":          {s: "I5", want: 'I', width: 5},
		"F10.2":       {s: "F10.2", want: 'F', width: 10},
		"E12.3":       {s: "E12.3", want: 'E', width: 12},
		"D20.6":       {s: "D20.6", want: 'D', width: 20},
		"too short":   {s: "A", wantErr: true},
		"unsupported": {s: "X5", wantErr: true},
		"zero width":  {s: "I0", wantErr: true},
		"negative":    {s: "I-5", wantErr: true},
		"A with dot":  {s: "A5.2", wantErr: true},
		"I with dot":  {s: "I5.2", wantErr: true},
		"non numeric": {s: "Iab", wantErr: true},
		"bad decimal": {s: "F5.xy", wantErr: true},
		"spaces":      {s: "  A10  ", want: 'A', width: 10},
	}
	for name, tt := range tests {
		t.Run(name, func(t *testing.T) {
			code, width, err := parseAsciiFormat(tt.s)

			if (err != nil) != tt.wantErr {
				t.Fatalf("parseAsciiFormat err=%v wantErr=%v", err, tt.wantErr)
			}

			if tt.wantErr {
				return
			}

			if code != tt.want || width != tt.width {
				t.Errorf("parseAsciiFormat=(%c, %d) want=(%c, %d)", code, width, tt.want, tt.width)
			}
		})
	}
}

// asciiColSpec describes a single column of a test ASCII table. bcol is the
// 1-based starting column (TBCOLn) and values holds the raw field text per row.
type asciiColSpec struct {
	form   string
	bcol   int
	values []string
}

// newHDU creates an HDU from headers and raw data.
func newHDU(h Headers, data []byte) HDU {
	return HDU{Headers: h, Data: data}
}

// dryPadData returns a copy of data without any block padding
// (HDU.Data never contains padding).
func dryPadData(data []byte) []byte {
	return slices.Clone(data)
}

// newAsciiTableHDU builds an ASCII TABLE HDU with the given EXTNAME.
func newAsciiTableHDU(extName string, rowWidth, rows int, cols []asciiColSpec) HDU {
	u := asciiTableHDU(rowWidth, rows, cols)
	u.Headers["EXTNAME"] = extName
	return u
}

// asciiTableHDU builds an ASCII TABLE HDU of rows rows, each rowWidth bytes
// wide. Fields are placed at TBCOLn, the remaining bytes are spaces.
func asciiTableHDU(rowWidth, rows int, cols []asciiColSpec) HDU {
	return asciiTableHDUExtra(rowWidth, rows, cols, nil)
}

// asciiTableHDUExtra works like asciiTableHDU and additionally sets extra
// per-column keywords: extra[n][key] becomes the header key+n (e.g. TNULL1).
func asciiTableHDUExtra(rowWidth, rows int, cols []asciiColSpec, extra map[int]map[string]string) HDU {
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
			if r < rows && c.bcol >= 1 {
				copy(data[r*rowWidth+c.bcol-1:], v)
			}
		}
	}

	for n, kv := range extra {
		for k, v := range kv {
			h[k+strconv.Itoa(n)] = v
		}
	}

	return newHDU(h, data)
}

// asciiTableHDUWithPcount builds a single-column ASCII TABLE HDU with the
// given (invalid) PCOUNT.
func asciiTableHDUWithPcount(rowWidth, rows, pcount int) HDU {
	u := asciiTableHDU(rowWidth, rows, []asciiColSpec{
		{form: "A" + strconv.Itoa(rowWidth), bcol: 1},
	})

	u.Headers["PCOUNT"] = strconv.Itoa(pcount)
	return u
}

// binHDU builds a BINTABLE HDU with the given row width in bytes, row count,
// comma-separated TFORMs and raw data.
func binHDU(rowWidth, rows int, tform string, data []byte, extra map[string]string) HDU {
	return binHDUExtra(rowWidth, rows, tform, data, extra)
}

// binHDUExtra works like binHDU and additionally sets extra header keywords.
// Keys ending with a digit (e.g. TTYPE2, NAXIS1) are used as is; other keys
// (e.g. TNULL) are applied to the first column (TNULL1).
func binHDUExtra(rowWidth, rows int, tform string, data []byte, extra map[string]string) HDU {
	forms := strings.Split(tform, ",")
	h := Headers{
		"XTENSION": "BINTABLE",
		"BITPIX":   "8",
		"NAXIS":    "2",
		"NAXIS1":   strconv.Itoa(rowWidth),
		"NAXIS2":   strconv.Itoa(rows),
		"PCOUNT":   "0",
		"GCOUNT":   "1",
		"TFIELDS":  strconv.Itoa(len(forms)),
	}

	for i, f := range forms {
		h["TFORM"+strconv.Itoa(i+1)] = f
	}

	for k, v := range extra {
		if last := k[len(k)-1]; last < '0' || last > '9' {
			k += "1"
		}

		h[k] = v
	}

	return newHDU(h, data)
}

// binVarHDU builds a BINTABLE HDU with a single variable-length array column
// ('P' or, if wide, 'Q') of elem type. elemSize is the element size in bytes,
// rows holds the raw heap bytes of every row's array.
func binVarHDU(elemSize int, wide bool, elem byte, rows [][]byte) HDU {
	var desc, heap []byte
	for _, r := range rows {
		count, offset := len(r)/elemSize, len(heap)
		if wide {
			desc = binary.BigEndian.AppendUint64(desc, uint64(count))
			desc = binary.BigEndian.AppendUint64(desc, uint64(offset))
		} else {
			desc = binary.BigEndian.AppendUint32(desc, uint32(count))
			desc = binary.BigEndian.AppendUint32(desc, uint32(offset))
		}

		heap = append(heap, r...)
	}

	code := "P"
	if wide {
		code = "Q"
	}

	u := binHDU(len(desc)/max(len(rows), 1), len(rows), "1"+code+string(elem), append(desc, heap...), nil)
	u.Headers["PCOUNT"] = strconv.Itoa(len(heap))

	return u
}

func bigInt16(vals ...int16) []byte {
	var b []byte
	for _, v := range vals {
		b = binary.BigEndian.AppendUint16(b, uint16(v))
	}

	return b
}

func bigInt32(vals ...int32) []byte {
	var b []byte
	for _, v := range vals {
		b = binary.BigEndian.AppendUint32(b, uint32(v))
	}

	return b
}

func bigInt64(vals ...int64) []byte {
	var b []byte
	for _, v := range vals {
		b = binary.BigEndian.AppendUint64(b, uint64(v))
	}

	return b
}

func bigFloat32(vals ...float32) []byte {
	var b []byte
	for _, v := range vals {
		b = binary.BigEndian.AppendUint32(b, math.Float32bits(v))
	}

	return b
}

func bigFloat64(vals ...float64) []byte {
	var b []byte
	for _, v := range vals {
		b = binary.BigEndian.AppendUint64(b, math.Float64bits(v))
	}

	return b
}

func bigComplex64(vals ...complex64) []byte {
	var b []byte
	for _, v := range vals {
		b = append(b, bigFloat32(real(v), imag(v))...)
	}

	return b
}

func bigComplex128(vals ...complex128) []byte {
	var b []byte
	for _, v := range vals {
		b = append(b, bigFloat64(real(v), imag(v))...)
	}

	return b
}

// namedHDU sets TTYPE1 of a single-column HDU to name.
func namedHDU(u HDU, name string) HDU {
	u.Headers["TTYPE1"] = name
	return u
}

// wantRowCount checks that the table, every column and the NAXIS2 header
// report n rows.
func wantRowCount(t *testing.T, tbl *Table, n int) {
	t.Helper()

	if tbl.RowCount != n {
		t.Errorf("RowCount=%d want %d", tbl.RowCount, n)
	}

	for _, c := range tbl.Columns {
		if c.Len() != n {
			t.Errorf("column %q Len=%d want %d", c.Meta().Name, c.Len(), n)
		}
	}

	if got := tbl.Headers["NAXIS2"]; got != strconv.Itoa(n) {
		t.Errorf("NAXIS2=%q want %q", got, strconv.Itoa(n))
	}
}

// wantColumn checks the data of the named column against want.
func wantColumn[T any](t *testing.T, tbl *Table, name string, want []T) {
	t.Helper()

	got, err := GetColumn[T](tbl, name)
	if err != nil {
		t.Errorf("GetColumn(%s): %v", name, err)
		return
	}

	if !reflect.DeepEqual(got, want) {
		t.Errorf("column %s=%v want %v", name, got, want)
	}
}

// rowCall records a single fn invocation of Table.ForEachRow.
type rowCall struct {
	ix   int
	vals []any
}

// nullsLastCmp returns a comparator for T values that places nil (null) after
// all values. Values are ordered ascending, or descending when desc is true.
func nullsLastCmp[T cmp.Ordered](desc bool) func(a, b any) int {
	return func(a, b any) int {
		switch {
		case a == nil && b == nil:
			return 0
		case a == nil:
			return 1
		case b == nil:
			return -1
		}

		if desc {
			return cmp.Compare(b.(T), a.(T))
		}
		return cmp.Compare(a.(T), b.(T))
	}
}

// sortedAs asserts that c is a *TypedColumn[T] and returns it.
func sortedAs[T any](t *testing.T, c Column) *TypedColumn[T] {
	t.Helper()

	tc, ok := c.(*TypedColumn[T])
	if !ok {
		t.Fatalf("Sort returned %T, want *TypedColumn", c)
	}

	return tc
}
