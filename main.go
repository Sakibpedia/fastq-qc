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
	Records int     `json:"records"`
	MeanQ   float64 `json:"mean_phred"`
	MinQ    int     `json:"min_phred"`
	LowBases int    `json:"bases_below_q20"`
}

func quality(line string) (int, int) {
	sum, low, min := 0, 0, 200
	for _, c := range line {
		q := int(c) - 33
		sum += q
		if q < 20 {
			low++
		}
		if q < min {
			min = q
		}
	}
	if len(line) == 0 {
		return 0, 0
	}
	return sum / len(line), low
}

func qc(path string) (QualityReport, error) {
	f, err := os.Open(path)
	if err != nil {
		return QualityReport{}, err
	}
	defer f.Close()
	scanner := bufio.NewScanner(f)
	report := QualityReport{MinQ: 200}
	n := 0
	for scanner.Scan() {
		n++
		if n%4 == 0 {
			mean, low := quality(strings.TrimSpace(scanner.Text()))
			report.Records++
			report.MeanQ += float64(mean)
			report.LowBases += low
			if mean < report.MinQ {
				report.MinQ = mean
			}
		}
	}
	if report.Records > 0 {
		report.MeanQ /= float64(report.Records)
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
