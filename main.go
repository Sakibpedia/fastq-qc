package main

import (
	"bufio"
	"encoding/json"
	"fmt"
	"math"
	"os"
	"sort"
	"strconv"
	"strings"
)

var (
	_ = bufio.NewScanner
	_ = json.Marshal
	_ = math.Max
	_ = sort.Strings
	_ = strconv.Itoa
)

type Fasta struct {
	ID  string `json:"id"`
	Seq string `json:"sequence"`
}

func readFasta(path string) ([]Fasta, error) {
	f, err := os.Open(path)
	if err != nil {
		return nil, err
	}
	defer f.Close()
	var out []Fasta
	var current *Fasta
	scanner := bufio.NewScanner(f)
	for scanner.Scan() {
		line := strings.TrimSpace(scanner.Text())
		if strings.HasPrefix(line, ">") {
			out = append(out, Fasta{ID: strings.TrimSpace(line[1:])})
			current = &out[len(out)-1]
			continue
		}
		if current != nil && line != "" {
			current.Seq += strings.ToUpper(line)
		}
	}
	return out, scanner.Err()
}

func firstSeq(path string) (Fasta, error) {
	items, err := readFasta(path)
	if err != nil {
		return Fasta{}, err
	}
	if len(items) == 0 {
		return Fasta{}, fmt.Errorf("no sequences in %s", path)
	}
	return items[0], nil
}

func emit(v any) {
	b, _ := json.MarshalIndent(v, "", "  ")
	fmt.Println(string(b))
}

func die(err error) {
	if err != nil {
		fmt.Fprintln(os.Stderr, err)
		os.Exit(1)
	}
}

func usage(tool string) {
	fmt.Printf("usage: %s <input.fasta>\n", tool)
	os.Exit(2)
}

type QualityReport struct {
	Records            int     `json:"records"`
	TotalBases         int     `json:"total_bases"`
	MeanQ              float64 `json:"mean_phred"`
	MinQ               int     `json:"min_phred"`
	BasesBelowQ20      int     `json:"bases_below_q20"`
	Q20Percent         float64 `json:"q20_percent"`
	Q30Percent         float64 `json:"q30_percent"`
	AmbiguousBases     int     `json:"ambiguous_bases"`
	GCPercent          float64 `json:"gc_percent"`
	MinLength          int     `json:"min_read_length"`
	MaxLength          int     `json:"max_read_length"`
	MeanLength         float64 `json:"mean_read_length"`
	ReadN50            int     `json:"read_n50"`
	DuplicateReads     int     `json:"duplicate_reads"`
	DuplicationPercent float64 `json:"duplication_percent"`
	AdapterSignal      bool          `json:"adapter_signal"`
	AdapterCandidates  []AdapterHit  `json:"adapter_candidates"`
}

type AdapterHit struct {
	End     string  `json:"end_12mer"`
	Count   int     `json:"count"`
	Percent float64 `json:"percent_of_reads"`
}

func qc(path string) (QualityReport, error) {
	f, err := os.Open(path)
	if err != nil {
		return QualityReport{}, err
	}
	defer f.Close()

	scanner := bufio.NewScanner(f)
	scanner.Buffer(make([]byte, 64*1024), 16*1024*1024)
	report := QualityReport{MinQ: 200, MinLength: int(^uint(0) >> 1)}
	lengths := []int{}
	seen := map[string]bool{}
	endCounts := map[string]int{}
	lineNumber, sequence := 0, ""

	for scanner.Scan() {
		lineNumber++
		line := strings.TrimSpace(scanner.Text())
		switch lineNumber % 4 {
		case 2:
			sequence = strings.ToUpper(line)
			length := len(sequence)
			lengths = append(lengths, length)
			if length < report.MinLength {
				report.MinLength = length
			}
			if length > report.MaxLength {
				report.MaxLength = length
			}
			report.TotalBases += length
			report.AmbiguousBases += strings.Count(sequence, "N")
			report.GCPercent += float64(strings.Count(sequence, "G") + strings.Count(sequence, "C"))
			if seen[sequence] {
				report.DuplicateReads++
			}
			seen[sequence] = true
			if length >= 4 {
				size := 12
				if length < size {
					size = length
				}
				endCounts[sequence[length-size:]]++
			}
		case 0:
			total, q20, q30, low, min := 0, 0, 0, 0, 200
			for _, c := range line {
				q := int(c) - 33
				total += q
				if q >= 20 {
					q20++
				}
				if q >= 30 {
					q30++
				}
				if q < 20 {
					low++
				}
				if q < min {
					min = q
				}
			}
			if len(line) > 0 {
				report.Records++
				report.MeanQ += float64(total) / float64(len(line))
				report.BasesBelowQ20 += low
				report.Q20Percent += float64(q20) / float64(len(line)) * 100
				report.Q30Percent += float64(q30) / float64(len(line)) * 100
				if min < report.MinQ {
					report.MinQ = min
				}
			}
		}
	}

	if report.Records > 0 {
		report.MeanQ /= float64(report.Records)
		report.Q20Percent /= float64(report.Records)
		report.Q30Percent /= float64(report.Records)
		report.MeanLength = float64(report.TotalBases) / float64(report.Records)
		report.DuplicationPercent = float64(report.DuplicateReads) / float64(report.Records) * 100
	}
	if report.TotalBases > 0 {
		report.GCPercent = report.GCPercent / float64(report.TotalBases) * 100
	} else {
		report.MinLength = 0
	}
	if len(lengths) > 0 {
		sorted := append([]int{}, lengths...)
		sort.Ints(sorted)
		total, running := 0, 0
		for _, n := range sorted {
			total += n
		}
		for _, n := range sorted {
			running += n
			if running*2 >= total {
				report.ReadN50 = n
				break
			}
		}
	}
	type pair struct {
		key   string
		count int
	}
	ranked := []pair{}
	for key, count := range endCounts {
		ranked = append(ranked, pair{key, count})
	}
	sort.Slice(ranked, func(i, j int) bool { return ranked[i].count > ranked[j].count })
	for i, item := range ranked {
		if i >= 5 {
			break
		}
		pct := 0.0
		if report.Records > 0 {
			pct = float64(item.count) / float64(report.Records) * 100
		}
		report.AdapterCandidates = append(report.AdapterCandidates, AdapterHit{item.key, item.count, pct})
		if pct >= 1.0 {
			report.AdapterSignal = true
		}
	}
	return report, scanner.Err()
}

func main() {
	if len(os.Args) < 2 {
		fmt.Println("usage: fastq-qc <reads.fastq>")
		os.Exit(2)
	}
	report, err := qc(os.Args[1])
	die(err)
	emit(report)
}
