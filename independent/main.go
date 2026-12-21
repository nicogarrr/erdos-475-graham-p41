package main

import (
	"encoding/json"
	"flag"
	"fmt"
	"math/bits"
	"os"
	"path/filepath"
	"sync"
	"time"
)

const p = 41
const n = p - 1
const full = (uint64(1) << p) - 1
const residues = full ^ 1
const ring = (uint64(1) << n) - 1
const version = 1

type job struct {
	Prefix            uint64
	L, Period, Weight int
}
type receipt struct {
	Version, T                                         int
	Job                                                job
	Orbits, Verified, OrbitSum, WitnessSum, Backtracks uint64
}

var expected = map[int]uint64{27: 300830572, 26: 580175184, 25: 1005633632, 24: 1571305702, 23: 2218309470}

// This search tree generates necklaces without first enumerating all subsets.
// The minimal period prefix can be continued by copying its next bit; if it
// would copy a zero, a one is the only other admissible extension. In that
// branch the entire prefix is the new period. Keep complete periodic words.
func extend(j job, limit, weight, split int, emit func(job)) {
	if j.Weight > weight || j.Weight+limit-j.L < weight {
		return
	}
	if j.L == split {
		emit(j)
		return
	}
	at := j.L - j.Period
	b := int(j.Prefix >> uint(j.L-1-at) & 1)
	extend(job{j.Prefix<<1 | uint64(b), j.L + 1, j.Period, j.Weight + b}, limit, weight, split, emit)
	if b == 0 {
		extend(job{j.Prefix<<1 | 1, j.L + 1, j.L + 1, j.Weight + 1}, limit, weight, split, emit)
	}
}

// Separate canonicality test: of all cyclic rotations it suffices to test the
// ones immediately after a one. A rotation pretending to start further into
// the same zero run is lexicographically larger than the start of that run.
func canonical(w uint64, n int) bool {
	if w == 0 {
		return true
	}
	ring := uint64(1)<<uint(n) - 1
	for v := w &^ 1; v != 0; v &= v - 1 {
		k := uint(bits.TrailingZeros64(v))
		if ((w>>k)|(w<<uint(n-int(k))))&ring < w {
			return false
		}
	}
	return w&1 == 1 || w == ring
}

func generator() (powers [n]uint8) {
	for g := 2; g < p; g++ {
		x, seen := 1, uint64(0)
		for i := 0; i < n; i++ {
			powers[i] = uint8(x)
			seen |= 1 << uint(x)
			x = x * g % p
		}
		if seen == residues {
			return powers
		}
	}
	panic("no generator")
}

func fieldSet(word uint64, powers *[n]uint8) (set uint64, end uint) {
	set = residues
	sum := 0
	for w := word; w != 0; w &= w - 1 {
		x := powers[n-1-bits.TrailingZeros64(w)]
		set &^= 1 << x
		sum += int(x)
	}
	return set, uint((p - sum%p) % p)
}

func mix(x uint64) uint64 {
	x = (x ^ (x >> 30)) * 0xbf58476d1ce4e5b9
	x = (x ^ (x >> 27)) * 0x94d049bb133111eb
	return x ^ (x >> 31)
}

type finder struct {
	path  [n]uint8
	seed  uint64
	tried uint64
	fuel  int
}

// In the current sum's frame, a forbidden residue maps to a forbidden next
// increment. Each move rotates the frame by that increment and marks zero.
// Reserve the total for the final step. Prefix s_0 is NOT marked as visited.
func (f *finder) dfs(left, blocked uint64, depth int) bool {
	if left&(left-1) == 0 {
		f.path[depth] = uint8(bits.TrailingZeros64(left))
		return true
	}
	if f.fuel <= 0 {
		return false
	}
	f.fuel--
	choices := left &^ blocked
	if choices != 0 {
		x := f.seed
		x ^= x << 13
		x ^= x >> 7
		x ^= x << 17
		f.seed = x
		cutoff := uint((uint64(uint32(x)) * p) >> 32)
		hi := choices & (full << cutoff)
		for choices != 0 && f.fuel > 0 {
			first := hi
			if first == 0 {
				first = choices
			}
			a := uint(bits.TrailingZeros64(first))
			b := uint64(1) << a
			f.path[depth] = uint8(a)
			if f.dfs(left^b, ((blocked>>a)|(blocked<<(p-a)))&full|1, depth+1) {
				return true
			}
			f.tried++
			hi &^= b
			choices &^= b
		}
	}
	return false
}

// Simple independent verifier: check membership and uniqueness of the input
// permutation, then accumulate each partial sum in absolute coordinates.
func check(set uint64, path []uint8) bool {
	if len(path) != bits.OnesCount64(set) {
		return false
	}
	var seen uint64
	sum := 0
	for _, a := range path {
		if a == 0 || a >= p {
			return false
		}
		b := uint64(1) << a
		if set&b == 0 {
			return false
		}
		set ^= b
		sum += int(a)
		if sum >= p {
			sum -= p
		}
		b = uint64(1) << uint(sum)
		if seen&b != 0 {
			return false
		}
		seen |= b
	}
	return set == 0
}

func sweep(j job, t int, powers *[n]uint8, r *receipt) {
	if j.Weight > n-t || j.Weight+n-j.L < n-t {
		return
	}
	if j.L == n {
		if n%j.Period != 0 {
			return
		}
		if j.Weight != n-t || !canonical(j.Prefix, n) {
			panic(fmt.Sprintf("invalid necklace %010x", j.Prefix))
		}
		set, end := fieldSet(j.Prefix, powers)
		f := finder{seed: mix(j.Prefix+0x9e3779b97f4a7c15) | 1}
		found := false
		for _, fuel := range [...]int{160, 512, 2048, 8192, 32768, 131072, 1048576} {
			f.fuel = fuel
			if f.dfs(set, uint64(1)<<end, 0) {
				found = true
				break
			}
		}
		if !found {
			panic(fmt.Sprintf("unresolved witness: t=%d necklace=%010x set=%011x", t, j.Prefix, set))
		}
		if !check(set, f.path[:t]) {
			panic(fmt.Sprintf("invalid witness: t=%d necklace=%010x set=%011x", t, j.Prefix, set))
		}
		r.Orbits++
		r.Verified++
		r.OrbitSum += mix(j.Prefix)
		// Mix the ordering to make re-runs comparable, not as a proof of validity.
		hash := j.Prefix
		for _, x := range f.path[:t] {
			hash = hash*43 + uint64(x)
		}
		r.WitnessSum += mix(hash)
		r.Backtracks += f.tried
		return
	}
	b := int(j.Prefix >> uint(j.Period-1) & 1)
	sweep(job{j.Prefix<<1 | uint64(b), j.L + 1, j.Period, j.Weight + b}, t, powers, r)
	if b == 0 {
		sweep(job{j.Prefix<<1 | 1, j.L + 1, j.L + 1, j.Weight + 1}, t, powers, r)
	}
}

func must(err error) {
	if err != nil {
		panic(err)
	}
}
func read(path string, t int, j job) (receipt, bool) {
	data, err := os.ReadFile(path)
	if os.IsNotExist(err) {
		return receipt{}, false
	}
	must(err)
	var r receipt
	must(json.Unmarshal(data, &r))
	if r.Version != version || r.T != t || r.Job != j || r.Orbits != r.Verified {
		panic("inconsistent checkpoint: " + path)
	}
	return r, true
}
func file(dir string, index int) string { return filepath.Join(dir, fmt.Sprintf("%05d.json", index)) }

func main() {
	t := flag.Int("t", 27, "layer, 23 through 27")
	seconds := flag.Int("seconds", 90, "stop assigning new prefix jobs after this many seconds; zero means no limit")
	split := flag.Int("split", 15, "partition by this many prefix bits (constant across checkpoints)")
	workers := flag.Int("workers", 2, "number of workers")
	reportOnly := flag.Bool("report", false, "read the current checkpoint only")
	dir := flag.String("out", "runs", "checkpoint root")
	flag.Parse()
	if expected[*t] == 0 || *split < 2 || *split > 22 || *workers < 1 || *seconds < 0 {
		panic("invalid options")
	}
	path := filepath.Join(*dir, fmt.Sprintf("t%d-l%d-v%d", *t, *split, version))
	must(os.MkdirAll(path, 0755))
	powers := generator()
	var jobs []job
	extend(job{Prefix: 0, L: 1, Period: 1}, n, n-*t, *split, func(j job) { jobs = append(jobs, j) })
	indices := make(chan int)
	var wg sync.WaitGroup
	if !*reportOnly {
		for w := 0; w < *workers; w++ {
			wg.Add(1)
			go func() {
				defer wg.Done()
				for k := range indices {
					j := jobs[k]
					name := file(path, k)
					if _, ok := read(name, *t, j); ok {
						continue
					}
					r := receipt{Version: version, T: *t, Job: j}
					sweep(j, *t, &powers, &r)
					data, err := json.Marshal(r)
					must(err)
					tmp, err := os.CreateTemp(path, ".pending-")
					must(err)
					_, err = tmp.Write(append(data, '\n'))
					must(err)
					must(tmp.Close())
					must(os.Rename(tmp.Name(), name))
				}
			}()
		}
		begin := time.Now()
		for k := range jobs {
			if *seconds > 0 && time.Since(begin) >= time.Duration(*seconds)*time.Second {
				break
			}
			indices <- k
		}
		close(indices)
		wg.Wait()
	}
	var sum receipt
	count := 0
	for k, j := range jobs {
		if r, ok := read(file(path, k), *t, j); ok {
			count++
			sum.Orbits += r.Orbits
			sum.Verified += r.Verified
			sum.OrbitSum += r.OrbitSum
			sum.WitnessSum += r.WitnessSum
			sum.Backtracks += r.Backtracks
		}
	}
	fmt.Printf("p=%d t=%d jobs=%d/%d orbits=%d validated=%d Burnside=%d orbitSum=%016x witnessSum=%016x backtracks=%d complete=%t\n", p, *t, count, len(jobs), sum.Orbits, sum.Verified, expected[*t], sum.OrbitSum, sum.WitnessSum, sum.Backtracks, count == len(jobs))
	if count == len(jobs) && (sum.Orbits != expected[*t] || sum.Verified != sum.Orbits) {
		panic("serious discrepancy: full sweep differs from Burnside or validated count")
	}
}
