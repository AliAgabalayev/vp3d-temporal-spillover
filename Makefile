.PHONY: replay test verify
replay:
	python3 -m src.artifact --out build
	python3 -m src.demo
test:
	python3 -m unittest discover -s tests -v
verify: test replay
	for f in spillover.png diagnostics.png; do cmp "figures/$$f" "build/$$f"; done
	cd figures && sha256sum -c SHA256SUMS
