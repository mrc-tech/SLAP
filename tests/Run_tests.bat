gcc -std=c99 -Wall -Wextra -Wpedantic -O2 test_SLAP.c -lm -o test_SLAP.exe
gcc -std=c99 -Wall -Wextra -Wpedantic -O2 test1_basicops.c -lm -o test1_basicops.exe
gcc -std=c99 -Wall -Wextra -Wpedantic -O2 test2_solvers.c -lm -o test2_solvers.exe
gcc -std=c99 -Wall -Wextra -Wpedantic -O2 test3_operations.c -lm -o test3_operations.exe


test_SLAP
test1_basicops
test2_solvers
test3_operations

pause