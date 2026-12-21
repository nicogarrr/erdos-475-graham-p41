package main

import (
	"math/bits"
	"testing"
)

func TestSmallNecklaces(t *testing.T) {
	for n := 2; n <= 15; n++ {
		ring := uint64(1)<<n - 1
		for weight := 0; weight < n; weight++ {
			got := make(map[uint64]bool)
			extend(job{L: 1, Period: 1}, n, weight, n, func(j job) {
				if n%j.Period != 0 {
					return
				}
				if got[j.Prefix] {
					t.Fatalf("duplicate n=%d word=%x", n, j.Prefix)
				}
				got[j.Prefix] = true
			})
			for w := uint64(0); w <= ring; w++ {
				if bits.OnesCount64(w) != weight {
					continue
				}
				min := true
				for k := 1; k < n; k++ {
					if ((w>>k)|(w<<(n-k)))&ring < w {
						min = false
						break
					}
				}
				if min != got[w] || min != canonical(w, n) {
					t.Fatalf("n=%d w=%x want=%t enumeration=%t canonicality=%t", n, w, min, got[w], canonical(w, n))
				}
			}
		}
	}
}

func mask(xs ...uint8) (m uint64) {
	for _, x := range xs {
		m |= 1 << x
	}
	return
}
func TestWitnessPredicate(t *testing.T) {
	for _, c := range []struct {
		set  uint64
		path []uint8
		want bool
	}{
		{mask(1, 40), []uint8{1, 40}, true},        // final zero is permitted
		{mask(1, 40, 2), []uint8{1, 40, 2}, true},  // intermediate zero is permitted
		{mask(1, 2, 39), []uint8{1, 2, 39}, false}, // repeats 1
		{mask(1, 2, 39), []uint8{1, 2, 1}, false},  // repeats element
		{mask(1, 2, 39), []uint8{1, 2, 40}, false}, // outside set
		{mask(1, 2, 39), []uint8{1, 2, 41}, false}, // outside field residue range
		{mask(1, 2, 39), []uint8{1, 2}, false},     // truncated
	} {
		if g := check(c.set, c.path); g != c.want {
			t.Errorf("path=%v got=%t want=%t", c.path, g, c.want)
		}
	}
}

func TestSearchOnSmallSets(t *testing.T) {
	for w := uint64(1); w < 1<<10; w++ {
		set := w << 1
		sum := 0
		for rem := set; rem != 0; rem &= rem - 1 {
			sum += bits.TrailingZeros64(rem)
		}
		f := finder{seed: mix(w) | 1, fuel: 100000}
		if !f.dfs(set, uint64(1)<<uint(sum%p), 0) || !check(set, f.path[:bits.OnesCount64(set)]) {
			t.Fatalf("set=%x", set)
		}
	}
}
