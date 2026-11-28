package main

import "testing"

func TestQuality(t *testing.T) {
	mean, low := quality("IIII")
	if mean != 40 || low != 0 {
		t.Fatalf("unexpected %d %d", mean, low)
	}
	if _, low := quality("!!!!"); low != 4 {
		t.Fatal("low-base count wrong")
	}
}
