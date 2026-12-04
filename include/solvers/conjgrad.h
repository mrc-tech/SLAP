/*
	Conjugate gradient solver
*/
#ifndef SLAP_CONJ_GRAD
#define SLAP_CONJ_GRAD

SLAP_INLINE TYPE first_member(mat *m){ return m->data[0]; }


mat* mat_conjgrad(const mat *A, const mat *b)
{
	/* * Risolve il sistema lineare Ax = b usando il Gradiente Coniugato.
	 * A deve essere Simmetrica e Definita Positiva.
	 * x e' il vettore "initial guess" (di solito inizializzato a zero) e 
	 * conterra' il risultato finale.
	 */
	int n;
	int i, k, c, r;
	int max_iter; // Limite di sicurezza classico per CG
	mat *x, *rv, *p, *Ap; // column vector (all zero)
	short converged = 0;
	
	TYPE alpha, beta, r_dot_r, r_dot_r_new, p_Ap_dot, sum, norm_b;
	
	if(!A || !b){ SLAP_FAIL(SLAP_ERR_NULL, "mat_conjgrad", "A or b is NULL"); return NULL; }
	if(A->n_rows == 0 || A->n_rows != A->n_cols || b->n_rows != A->n_rows || b->n_cols != 1){ SLAP_FAIL(SLAP_ERR_DIM, "mat_conjgrad", "incompatible matrix/vector dimensions"); return NULL; }
	
	n = A->n_rows;
	max_iter = n * 2;
	
	x  = mat_new(n, 1);
	rv = mat_new(1, n); // Allocazioni iniziali (vengono fatte UNA SOLA VOLTA)
	p  = mat_new(1, n); // vettori riga sono piu' veloci in row-major
	Ap = mat_new(1, n); 
	if(!x || !rv || !p || !Ap){ mat_free(x); mat_free(rv); mat_free(p); mat_free(Ap); return NULL; }
	
	// 1. Inizializzazione: r = b - A*x
//	mat *Ax = mat_mul(A, x); // x e' zero. Quindi fa O(n^2) moltiplicazioni per zero e un'allocazione superflua
//	for(i = 0; i < n; i++) {
//		rv->data[i] = b->data[i] - Ax->data[i];
//		p->data[i] = rv->data[i]; // All'inizio, la direzione p_0 e' uguale al residuo r_0
//	}
//	mat_free(Ax); // Liberiamo subito Ax, non ci serve più
	memcpy(rv->data, b->data, n*sizeof(TYPE));
	memcpy(p->data,  b->data, n*sizeof(TYPE));
	
	r_dot_r = mat_dot(rv, rv); // Calcoliamo il prodotto scalare r^T * r iniziale
	norm_b  = SLAP_SQRT(r_dot_r); // Prima del ciclo calcola la norma di b
	if(norm_b == (TYPE)0.0){
		mat_free(rv);
		mat_free(p);
		mat_free(Ap);
		SLAP_SUCCESS();
		return x;
	}
	
	/* controllo rapido $O(n)$ prima del ciclo per scartare subito matrici con elementi
	diagonali $\le 0$ (condizione necessaria affinché una matrice sia SPD) */
//	for(i=0; i<n; i++){
//		if(A->data[i*n + i] <= SLAP_MIN_COEF){
//			SLAP_FAIL(SLAP_ERR_NOT_SPD, "mat_conjgrad", "non-positive diagonal entry");
//			return NULL;
//		}
//	}
	// controllo costoso (ma funziona "sicuramente"):
	if(!mat_is_spd(A)){
		SLAP_FAIL(SLAP_ERR_NOT_SPD, "mat_conjgrad", "non-positive diagonal entry");
		return NULL;
	}
	
	// CICLO PRINCIPALE
	for(k=0; k<max_iter; k++){
		
		if(sqrt(r_dot_r) / norm_b < SLAP_MIN_COEF){ converged = 1; break; } // Condizione di uscita: il residuo e' abbastanza vicino a zero?
		// in questo caso SLAP_MIN_COEF e' usata come una tolleranza normalizzata
		
		// -----------------------------------------------------------
		// CALCOLO DI Ap = A * p (INLINE E IN-PLACE)
		// -----------------------------------------------------------
		// Niente chiamate a funzione, niente malloc. Calcolo puro.
		for(r=0; r<n; r++){
			sum = (TYPE)0.0;
			for(c=0; c<n; c++) sum += A->data[r*n+c] * p->data[c];
			Ap->data[r] = sum; // Scriviamo nel vettore pre-allocato!
		}
		// -----------------------------------------------------------
		
		p_Ap_dot = mat_dot(p, Ap); // Prodotto scalare p^T * A * p
		if(p_Ap_dot <= SLAP_ALMOST_ZERO){ // Sicurezza per evitare divisioni per zero se la matrice e' malcondizionata
			mat_free(x);
			mat_free(rv);
			mat_free(p);
			mat_free(Ap);
			SLAP_FAIL(SLAP_ERR_NOT_SPD, "mat_conjgrad", "matrix is not positive-definite");
			return NULL;
		}
//		if (fabs(p_Ap_dot) < SLAP_ALMOST_ZERO) break;
		
		alpha = r_dot_r / p_Ap_dot; // alpha = (r^T * r) / (p^T * A * p)
		
		// AGGIORNAMENTO VETTORIALE INLINE
		// Sostituisce mat_add, mat_sub, mat_scale risparmiando 4 allocazioni a ciclo!
		for(i=0; i<n; i++){
			x ->data[i] += alpha * p->data[i];  // x_{k+1} = x_k + alpha * p_k
			rv->data[i] -= alpha * Ap->data[i]; // r_{k+1} = r_k - alpha * A * p_k
		}
		r_dot_r_new = mat_dot(rv, rv); // r_{k+1}^T * r_{k+1}
		/* conviene spostare il controllo di convergenza subito dopo r_dot_r_new = mat_dot(rv, rv); 
		per uscire prima di aggiornare beta e p quando il residuo e' gia' sotto soglia.*/
		if(SLAP_SQRT(r_dot_r_new) / norm_b < SLAP_MIN_COEF){
			converged = 1;
			break;
		}
		
		// AGGIORNAMENTO DIREZIONE INLINE
		beta = r_dot_r_new / r_dot_r; // beta = (r_{k+1}^T * r_{k+1}) / (r_k^T * r_k)
		for(i=0; i<n; i++) p->data[i] = rv->data[i] + beta * p->data[i]; // p_{k+1} = r_{k+1} + beta * p_k
		r_dot_r = r_dot_r_new; // Prepariamo r_dot_r per il prossimo ciclo
	}
	
	// Pulizia finale della memoria
	mat_free(rv);
	mat_free(p);
	mat_free(Ap);
	
	if(!converged) SLAP_FAIL(SLAP_ERR_CONVERGENCE, "mat_conjgrad", "failed to converge within max_iter");
	else SLAP_SUCCESS();
	
	return x;
}


//mat* mat_conjgrad(mat *A, mat *b) // forse dovrei usare const mat* ...
//{
//	// solve linear system A*x=b with conjugate gradient method
//	mat *x = mat_new(b->n_rows,1); // column vector (all zero)
//	mat *r, *p, *Ap;
//	TYPE rold, rnew, alpha;
//	int i;
//	
//	r = mat_mul(A, x); r = mat_sub(b, r);
//	p = mat_copy(r);
//	rold = first_member(mat_mul(mat_transpose(r), r)); // scalar product MEMORY LEAK!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
//	
//	for(i=0; i<x->n_rows; i++){
//		Ap = mat_mul(A, p);
//		alpha = rold / first_member(mat_mul(mat_transpose(p), Ap)); // MEMORY LEAK!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
//		mat_add_r(x, mat_scale(p,  alpha)); // update x
//		mat_sub_r(r, mat_scale(Ap, alpha)); // update r
//		rnew = first_member(mat_mul(mat_transpose(r),r)); // MEMORY LEAK!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
//		if (sqrt(rnew) < 1e-10) break; // convergence on desired precision
//		p = mat_add(r, mat_scale(p, rnew/rold)); // MEMORY LEAK!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
//		rold = rnew; // update (r^T * r)
//	}
//	
//	mat_free(r); mat_free(p); mat_free(Ap);
//	return x;
//}


#endif // SLAP_CONJ_GRAD
