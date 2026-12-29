.PHONY: test verify example bench clean

test:
	python3 -m unittest discover -s tests -v

verify:
	python3 tests/test_verify.py

example:
	python3 examples/minimal_example.py

bench:
	python3 experiments/bench_snap.py

clean:
	rm -rf __pycache__ src/__pycache__ tests/__pycache__ examples/__pycache__ experiments/__pycache__ experiments/data
