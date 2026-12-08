FC = gfortran
FFLAGS = -O3

TARGET = stiff_test
OBJS = precision_mod.o problem_mod.o integrators_mod.o stiff_mod.o main.o

all: $(TARGET)

$(TARGET): $(OBJS)
	$(FC) $(FFLAGS) -o $@ $(OBJS)

precision_mod.o: precision_mod.f90
	$(FC) $(FFLAGS) -c $<

problem_mod.o: problem_mod.f90 precision_mod.o
	$(FC) $(FFLAGS) -c $<

integrators_mod.o: integrators_mod.f90 problem_mod.o precision_mod.o
	$(FC) $(FFLAGS) -c $<

stiff_mod.o: stiff_mod.f90 integrators_mod.o problem_mod.o precision_mod.o
	$(FC) $(FFLAGS) -c $<

main.o: main.f90 stiff_mod.o integrators_mod.o problem_mod.o precision_mod.o
	$(FC) $(FFLAGS) -c $<

run: $(TARGET)
	./$(TARGET)
	python3 check_stiff.py

check:
	python3 check_stiff.py

clean:
	rm -f $(OBJS) $(TARGET) *.mod

cleanall: clean
	rm -f rosen.dat precor.dat

.PHONY: all run check clean cleanall
