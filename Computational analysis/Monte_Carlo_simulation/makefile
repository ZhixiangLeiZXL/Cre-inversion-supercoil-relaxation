
homf_c = cross.c homfly1_21.c polynomesAZ.c
homf_h = cross.h polynomesAZ.h ScoilHOMFLY.h
homf_src =  $(homf_c) $(homf_h)

all: forfun.so fwlc.so fbp.so monte clean

forfun.so: forfun.f90 
	f2py -c forfun.f90 -m forfun > forfun_f2py_output.txt

fwlc.so: fwlc.f90 forfun.f90 $(homf_src)
	f2py -c -DSCOIL $(homf_c) forfun.f90 fwlc.f90 -m fwlc > fwlc_f2py_output.txt

fbp.so: fbp.f90
	f2py -c fbp.f90 -m fbp > fbp_f2py_output.txt

monte: $(homf_src) fwlc.f90 forfun.f90 monte.f90
	gfortran -O3 -DSCOIL $(homf_c) forfun.f90 fwlc.f90 monte.f90 -o monte
	cp monte ../bin

# These lines tell make to check if any of these files have been modified
cross.c:
homfly1_21.c:
polynomesAZ.c:
cross.h: 
homfly1_21.h:
polynomesAZ.h:
ScoilHOMFLY.h:
#

.PHONY: clean
clean: 
	rm -f *.o *.mod
