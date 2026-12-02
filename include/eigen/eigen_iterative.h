/*
	Eigen-analysis using iterative methods
*/
#ifndef SLAP_EIGEN_ITERATIVE
#define SLAP_EIGEN_ITERATIVE




TYPE eigen_power_method(const mat *A, mat *eigenvec_out, TYPE tolerance, unsigned int max_iter) 
{
	/* * Trova l'autovalore dominante e il suo autovettore.
	 * A: Matrice quadrata
	 * eigenvec_out: (Opzionale) Vettore colonna pre-allocato nx1 dove salvare l'autovettore
	 * tolerance: Tolleranza per la convergenza (es. 1e-6)
	 * max_iter: Limite di sicurezza (es. 1000)
	 */
	unsigned int n, i, r, c, iter;
	mat *v, *w;
	TYPE lambda = (TYPE)0.0, lambda_old = (TYPE)0.0, norm, tol;
	short converged = 0;
	
	if(!A){ SLAP_SET_ERR(SLAP_ERR_NULL); return (TYPE)0.0; }
	if(A->n_rows != A->n_cols){ SLAP_SET_ERR(SLAP_ERR_DIM); return (TYPE)0.0; } // Solo matrici quadrate
	
	n = A->n_rows;
	tol = (tolerance > (TYPE)0.0) ? tolerance : SLAP_MIN_COEF;
	if(max_iter == 0) max_iter = 1000;
	
	v = mat_new(n, 1);
	w = mat_new(n, 1);
	if(!v || !w){ mat_free(v); mat_free(w); SLAP_SET_ERR(SLAP_ERR_MEM); return (TYPE)0.0; } // errore: non riesce ad allocare i vettori

	// Inizializziamo il vettore v con tutti 1.0 e lo normalizziamo
//	for(i=0; i<n; i++) v->data[i] = 1.0;
	/* inizializza v con valori non tutti uguali per evitare che v sia ortogonale 
	all'autovettore dominante su matrici simmetriche. */
	for(i=0; i<n; i++) v->data[i] = (TYPE)(1.0 + 0.1 * (double)i);
	norm = mat_l2norm(v);
	for(i=0; i<n; i++) v->data[i] /= norm; // versore (normalizzato)

	for(iter=0; iter<max_iter; iter++){
		
		// w = A * v (Fatto "inline" per evitare malloc/free lente in DOS)
		for(r=0; r<n; r++){
			w->data[r] = 0.0;
			for(c=0; c<n; c++){
				w->data[r] += A->data[r*n+c] * v->data[c];
			}
		}

		// 3. Calcolo del Quoziente di Rayleigh (lambda = v^T * w)
		lambda = (TYPE)0.0;
		for(i=0; i<n; i++) lambda += v->data[i] * w->data[i];

		// Controllo di convergenza relativo
		if(iter>0 && SLAP_FABS(lambda - lambda_old) <= tol * ((TYPE)1.0 + SLAP_FABS(lambda))){
			converged = 1;
			break;
		}
		lambda_old = lambda;

		// Normalizziamo w per ottenere il nuovo v
		norm = mat_l2norm(w);
		if(norm < SLAP_ALMOST_ZERO){ // Evita divisioni per zero
			lambda = (TYPE)0.0;
			converged = 1;
			break;
		}
		for(i=0; i<n; i++) v->data[i] = w->data[i] / norm;
	}

	// Se l'utente ha passato un vettore output, salviamo l'autovettore
	if(eigenvec_out && eigenvec_out->n_rows == n && eigenvec_out->n_cols == 1) {
		for(i=0; i<n; i++) eigenvec_out->data[i] = v->data[i];
	}

	mat_free(v);
	mat_free(w);
	
	if(!converged) SLAP_SET_ERR(SLAP_ERR_CONVERGENCE);
	else SLAP_SET_ERR(SLAP_OK); // tutto ok.
    
	return lambda;
}




/*
 * Calcola i 'k' autovalori dominanti (reali) e i relativi autovettori
 * tramite Simultaneous Subspace Iteration (Block Power Method + QR).
 * - eigenvecs_out: se != NULL, riceve una matrice n x k allocata con gli autovettori
 * Ritorna un vettore colonna k x 1 con gli autovalori.

Invece di calcolare gli autovalori uno alla volta con la deflazione (che accumula errori numerici 
su matrici non simmetriche), la Subspace Iteration evolve contemporaneamente un blocco di $k$ vettori 
ortonormali $V \in \mathbb{R}^{n \times k}$ applicando ripetutamente $Z = A V$ e ri-ortogonalizzando 
con la tua mat_qr_solve.

Restituisce i $k$ autovalori dominanti (in modulo) e, opzionalmente, la matrice $n \times k$ dei 
corrispondenti autovettori (esatti per matrici simmetriche; base di Schur per matrici generiche).

 */
mat* eigen_subspace_iter(const mat *A, unsigned int k, mat **eigenvecs_out, TYPE tolerance, unsigned int max_iter)
{
    unsigned int n, i, j, iter;
    mat *V, *Z, *eigvals;
    mat_qr *qr;
    TYPE tol, diff, max_diff, prev_val, cur_val;
    short converged = 0;

    if(!A) { SLAP_SET_ERR(SLAP_ERR_NULL); return NULL; }
    if(A->n_rows != A->n_cols){ SLAP_SET_ERR(SLAP_ERR_DIM); return NULL; }

    n = A->n_rows;
    if(k==0 || k>n){ SLAP_SET_ERR(SLAP_ERR_DIM); return NULL; }

    tol = (tolerance > (TYPE)0.0) ? tolerance : SLAP_MIN_COEF;
    if(max_iter == 0) max_iter = 1000;

    V = mat_new(n, k);
    eigvals = mat_new(k, 1);
    if(!V || !eigvals){ mat_free(V); mat_free(eigvals); return NULL; }

    /* Inizializza V con colonne linearmente indipendenti e ortonormalizza */
    for(i=0; i<n; i++){
        for(j=0; j<k; j++){
            V->data[i*k+j] = (i==j) ? (TYPE)1.0 : (TYPE)0.05 / (TYPE)(i+j+1);
        }
    }
    qr = mat_qr_solve(V);
    mat_free(V);
    if(!qr){ mat_free(eigvals); return NULL; }
    V = qr->Q;
    qr->Q = NULL;
    mat_qr_free(qr);

    for(iter=0; iter<max_iter; iter++){
        /* Z = A * V (n x k) */
        Z = mat_mul(A, V);
        if(!Z){ mat_free(V); mat_free(eigvals); return NULL; }

        /* R = V^T * Z (diagonale = quozienti di Rayleigh R_{j,j} = v_j^T * A * v_j) */
        max_diff = (TYPE)0.0;
        for(j=0; j<k; j++){
            cur_val = (TYPE)0.0;
            for(i=0; i<n; i++) cur_val += V->data[i*k+j] * Z->data[i*k+j];
            prev_val = eigvals->data[j];
            eigvals->data[j] = cur_val;

            diff = SLAP_FABS(cur_val - prev_val) / ((TYPE)1.0 + SLAP_FABS(cur_val));
            if(diff > max_diff) max_diff = diff;
        }

        /* Ortonormalizzazione di Z -> nuovo V */
        qr = mat_qr_solve(Z);
        mat_free(Z);
        if(!qr){ mat_free(V); mat_free(eigvals); return NULL; }
        mat_free(V);
        V = qr->Q;
        qr->Q = NULL;
        mat_qr_free(qr);

        if(iter>0 && max_diff<=tol){
            converged = 1;
            break;
        }
    }

    if(eigenvecs_out) *eigenvecs_out = V;
    else mat_free(V);

    if(!converged) SLAP_SET_ERR(SLAP_ERR_CONVERGENCE);
    else SLAP_SET_ERR(SLAP_OK);

    return eigvals;
}






#endif // SLAP_EIGEN_ITERATIVE
