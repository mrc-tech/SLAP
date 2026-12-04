gcc -std=c99 -Wall -Wextra -Wpedantic -O2 test_SLAP.c -lm -o test_SLAP.exe
gcc -std=c99 -Wall -Wextra -Wpedantic -O2 test_Cholesky.c -lm -o test_Cholesky.exe
gcc -std=c99 -Wall -Wextra -Wpedantic -O2 test1_basicops.c -lm -o test1_basicops.exe
gcc -std=c99 -Wall -Wextra -Wpedantic -O2 test2_solvers.c -lm -o test2_solvers.exe
gcc -std=c99 -Wall -Wextra -Wpedantic -O2 test3_operations.c -lm -o test3_operations.exe
gcc -std=c99 -Wall -Wextra -Wpedantic -O2 test4_sparse.c -lm -o test4_sparse.exe
gcc -std=c99 -Wall -Wextra -Wpedantic -O2 test5_eigen.c -lm -o test5_eigen.exe


test_SLAP
test_Cholesky
test1_basicops
test2_solvers
test3_operations
test4_sparse
test5_eigen

pause