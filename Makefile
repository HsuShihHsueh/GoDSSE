.PHONY: all run clean

all: clean build run

build: godsse.go godsse-*.go 
		go build -o GoDSSE godsse.go godsse-*.go
run: 
		@echo "Checking build..."
		@if [ -f "./GoDSSE" ]; then \
				clear;\
				echo "[s111_311351004HSH@Teaching go_dsse]$ ./GoDSSE"; \
				./GoDSSE ../pdbFiles/d1ak7a_@d.109.1.2.pdb; \
		else \
				echo "Build failed"; \
		fi

clean: 
		rm -f GoDSSE

