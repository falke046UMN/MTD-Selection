#!/bin/bash -l
#SBATCH --job-name=run_sim
#SBATCH --time=2:00:00
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=60
#SBATCH --mem=10g
#SBATCH --tmp=10g
#SBATCH --mail-type=ALL
#SBATCH --output=logs/run_sim_%j.log

module load R

# Install cmdstan. https://mc-stan.org/docs/cmdstan-guide/installation.html
# Compilation with cmdstan can only be done from cmdstan folder
cd ~/Dissertation/cmdstan/cmdstan-2.36.0

# compile stan files into executables
make ~/Dissertation/MTD-Selection/stan_files/crm_power
make ~/Dissertation/MTD-Selection/stan_files/crm_logistic
make ~/Dissertation/MTD-Selection/stan_files/multi_crm_power
cd ~/Dissertation/MTD-Selection
mv stan_files/crm_power stan_files/crm_power.out
mv stan_files/crm_logistic stan_files/crm_logistic.out
mv stan_files/multi_crm_power stan_files/multi_crm_power.out

# To run simulation
#   Compile sim.cpp
#   While compiling set D1=# of Agent A levels, D2=# of Agent B doses, MAX_COHORTS=# of cohorts
#   Then run compiled script with argument specifying method name to generate results
#   Method names are boin, keyboard, crm_power, multi_boin, multi_keyboard, multi_crm_power

g++ sim.cpp -fopenmp -o sim.out -D D1=4 -D D2=1 -D MAX_COHORTS=10

echo "BOIN"
./sim.out boin
echo "Keyboard"
./sim.out keyboard
echo "CRM Power"
./sim.out crm_power

g++ sim.cpp -fopenmp -o sim.out -D D1=5 -D D2=1 -D MAX_COHORTS=10

echo "BOIN"
./sim.out boin
echo "Keyboard"
./sim.out keyboard
echo "CRM Power"
./sim.out crm_power

g++ sim.cpp -fopenmp -o sim.out -D D1=6 -D D2=1 -D MAX_COHORTS=10

echo "BOIN"
./sim.out boin
echo "Keyboard"
./sim.out keyboard
echo "CRM Power"
./sim.out crm_power

g++ sim.cpp -fopenmp -o sim.out -D D1=4 -D D2=3 -D MAX_COHORTS=10

echo "Multi-BOIN"
./sim.out multi_boin
echo "Multi-Keyboard"
./sim.out multi_keyboard
echo "Multi-CRM Power"
./sim.out multi_crm_power

g++ sim.cpp -fopenmp -o sim.out -D D1=5 -D D2=3 -D MAX_COHORTS=10

echo "Multi-BOIN"
./sim.out multi_boin
echo "Multi-Keyboard"
./sim.out multi_keyboard
echo "Multi-CRM Power"
./sim.out multi_crm_power

g++ sim.cpp -fopenmp -o sim.out -D D1=6 -D D2=2 -D MAX_COHORTS=10

echo "Multi-BOIN"
./sim.out multi_boin
echo "Multi-Keyboard"
./sim.out multi_keyboard
echo "Multi-CRM Power"
./sim.out multi_crm_power

