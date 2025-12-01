# run mu2einit in top directory
# run muse setup HEAD in top directory:  
# run ./compile_mu2e.sh once in top directory, and every time after just run 
# make -j 8 in run_dir directory
#
# mu2einit
# muse setup HEAD
mkdir -p run_dir
cd run_dir
#
#export ROOT_INC=$(spack location -i root)/include
export GCC_INC=$(spack location -i gcc)/include
export VDT_INC=$(spack location -i vdt)/include
export JSON_INC=$(spack location -i nlohmann-json)/include/
export CLHEP_INC=$(spack location -i clhep)/include/

export LD_LIBRARY_PATH=$CLHEP_INC$GCC_INC:$VDT_INC:$LD_LIBRARY_PATH

cmake ../src -DCMAKE_CXX_STANDARD=20

make -j 8

cd ..
# after any subsequent change, run 'make -j 8'
