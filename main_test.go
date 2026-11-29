package main

import (
	"os"
	"path/filepath"
	"testing"
)

func TestFastqQC(t *testing.T) {
	dir := t.TempDir()
	path := filepath.Join(dir, "reads.fastq")
	content := "@r1\nAAGCCT\n+\nIIIIII\n@r2\nAAGCCT\n+\nFFFFFF\n"
	if err := os.WriteFile(path, []byte(content), 0644); err != nil {
		t.Fatal(err)
	}
	report, err := qc(path)
	if err != nil {
		t.Fatal(err)
	}
	if report.Records != 2 || report.ReadN50 != 6 || report.DuplicateReads != 1 {
		t.Fatalf("unexpected %+v", report)
	}
	if report.Q20Percent <= 0 || report.GCPercent <= 0 || report.MinQ < 0 {
		t.Fatalf("unexpected metrics %+v", report)
	}
	if !report.AdapterSignal || len(report.AdapterCandidates) == 0 {
		t.Fatal("repeated 3' adapter not detected")
	}
}
