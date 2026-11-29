package fits

import (
	"math"
	"reflect"
	"slices"
	"strconv"
	"testing"
)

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

// newHDU creates an HDU from headers and raw data.
func newHDU(h Headers, data []byte) HDU {
	return HDU{Headers: h, Data: data}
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
