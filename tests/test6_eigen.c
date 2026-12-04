#include <stdio.h>

#include "../include/SLAP.h" // Simple Linear Algebra Package


int main()
{
	mat *A, *B, *C, *D, *tmp;
	mat *v;
	TYPE l;
//	mat **eig_vecs;
	mat *vecs = NULL;
	
	mat *X, *Z, *X_rec;
	mat_pca *pca;
	TYPE lam, mse;
	
	
	
	printf("eigen_inverse_method : ");
//	A = mat_init(3,3, (double[]){1,2,3,4,5,2,7,5,9});
	A = mat_init(3,3, (double[]){2,0,3,1,5,-1,3,0,2}); // autovalori: -1, 5, 5
	v = mat_new(3,1);
	l = eigen_inverse_method(A, 0,v, 1.0e-10, 1000); // il piu' vicino e' -1
	if(fabs(l-(-1.0))<1.0e-9) printf("passed\n"); else printf("NOT PASSED!!!\n");
//	printf("%lf\n", l);
	printf("                     : ");
	l = eigen_inverse_method(A, 4,v, 1.0e-10, 1000); // il piu' vicino a 4 e' 5
	if(fabs(l-(5.0))<1.0e-9) printf("passed\n"); else printf("NOT PASSED!!!\n");
	
	// TESTARE ANCHE GLI AUTOVETTORI
//	mat_print(v);
	/*
	gli autovettori della matrice A sono
	[1,0,1]^T per lambda=5
	[-1,1/3,1]^T per lambda=-1
	*/
	
	printf("eigen_subspace_iter  : ");
	B = eigen_subspace_iter(A, 3, NULL, 1.0e-10, 1000); // restituisce 3 autovalori
	tmp = mat_init(3,1, (double[]){5,5,-1}); // vettore colonna con i 3 autovalori
	if(mat_equal(B,tmp,1.0e-8)) printf("passed\n"); else printf("NOT PASSED!!!\n");
	printf("                     : ");
	A = mat_init(4,4, (double[]){2,0,0,0,1,3,0,0,0,2,-1,0,0,0,4,5}); // autovalori: 2, 3, -1, 5
	B = eigen_subspace_iter(A, 4, &vecs, 1.0e-10, 1000); // restituisce 4 autovalori in ordine (dal piu' grande al piu' piccolo)
	tmp = mat_init(4,1, (double[]){5,3,2,-1}); // vettore colonna con i 4 autovalori
	if(mat_equal(B,tmp,1.0e-8)) printf("passed\n"); else printf("NOT PASSED!!!\n");
	
	// TESTARE ANCHE GLI AUTOVETTORI A*v=lambda*v
//	mat_print(vecs);
//	v = mat_getcol(vecs, 0); // prende la prima colonna
//	mat_print(mat_mul(A,v));
//	mat_print(mat_scale(v,mat_get(B,0,0)));
	printf("                     : ");
	v = mat_getcol(vecs, 0); // primo autovettore
	C = mat_mul(A,v);
	D = mat_scale(v,mat_get(B,0,0)); // primo autovalore
	if(mat_equal(C,D,1.0e-9)) printf("passed\n"); else printf("NOT PASSED!!!\n");
	printf("                     : ");
	v = mat_getcol(vecs, 1); // secondo autovettore
	C = mat_mul(A,v);
	D = mat_scale(v,mat_get(B,1,0)); // secondo autovalore
	if(mat_equal(C,D,1.0e-9)) printf("passed\n"); else printf("NOT PASSED!!!\n");
	printf("                     : ");
	v = mat_getcol(vecs, 2); // terzo autovettore
	if(mat_equal(mat_mul(A,v),mat_scale(v,mat_get(B,2,0)),1.0e-9)) printf("passed\n"); else printf("NOT PASSED!!!\n");
//	mat_print(mat_mul(A,v));
//	mat_print(mat_scale(v,mat_get(B,2,0)));
	printf("                     : ");
	v = mat_getcol(vecs, 3); // quarto autovettore
	if(mat_equal(mat_mul(A,v),mat_scale(v,mat_get(B,3,0)),1.0e-9)) printf("passed\n"); else printf("NOT PASSED!!!\n");
	
	
	

	printf("eigen_power_method   : ");
	A = mat_init(2, 2, (TYPE[]){2, 1, 1, 2}); // autovalori: 3 e 1
	v = mat_new(2, 1);
	lam = eigen_power_method(A, v, 1e-10, 1000);
	if(fabs(lam - 3.0) < 1e-9) printf("passed\n"); else printf("NOT PASSED!!!\n");
	mat_free(A); mat_free(v);

	printf("eigen_inverse (vec)  : ");
	A = mat_init(3, 3, (TYPE[]){2, 0, 3, 1, 5, -1, 3, 0, 2}); // autovalori: -1, 5, 5
	v = mat_new(3, 1);
	lam = eigen_inverse_method(A, 0.0, v, 1e-10, 1000); // autovalore -1
	if(mat_equal(mat_mul(A, v), mat_scale(v, lam), 1e-9)) printf("passed\n"); else printf("NOT PASSED!!!\n");
	mat_free(A); mat_free(v);

	printf("eigen_subspace (opp) : ");
	A = mat_init(2, 2, (TYPE[]){0, 5, 5, 0}); // autovalori opposti: 5 e -5
	vecs = NULL;
	B = eigen_subspace_iter(A, 2, &vecs, 1e-10, 1000);
	tmp = mat_init(2, 1, (TYPE[]){5, -5});
	if(mat_equal(B, tmp, 1e-8)) printf("passed\n"); else printf("NOT PASSED!!!\n");
	mat_free(A); mat_free(B); mat_free(tmp); mat_free(vecs);

	printf("mat_pca (exact)      : ");
	X = mat_init(4, 3, (TYPE[]){
		1.0, 2.0, 3.0,
		2.0, 4.0, 5.0,
		3.0, 6.0, 8.0,
		4.0, 8.0, 10.0
	});
	pca = mat_pca_fit(X, 3, 0);
	Z = mat_pca_transform(pca, X);
	X_rec = mat_pca_inverse_transform(pca, Z);
	mse = mat_pca_reconstruction_mse(X, X_rec);
	if(mse < 1e-20) printf("passed\n"); else printf("NOT PASSED!!!\n");
	mat_pca_free(pca); mat_free(X); mat_free(Z); mat_free(X_rec);

	printf("mat_pca (std+const)  : ");
	X = mat_init(4, 3, (TYPE[]){
		1.0, 5.0, 10.0,
		2.0, 5.0, 20.0,
		3.0, 5.0, 30.0,
		4.0, 5.0, 40.0
	}); // seconda colonna costante (varianza zero)
	pca = mat_pca_fit(X, 3, 1);
	Z = mat_pca_transform(pca, X);
	X_rec = mat_pca_inverse_transform(pca, Z);
	mse = mat_pca_reconstruction_mse(X, X_rec);
	if(mse < 1e-20) printf("passed\n"); else printf("NOT PASSED!!!\n");
	
	
	
	
	mat_pca_free(pca); mat_free(X); mat_free(Z); mat_free(X_rec);
	
	mat_free(A);
	mat_free(B);
	mat_free(C);
	mat_free(D);
	
	return 0;
}
