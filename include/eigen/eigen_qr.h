/*
	Eigen-analysis using QR decomposition
*/
#ifndef SLAP_EIGEN_QR
#define SLAP_EIGEN_QR


mat* eigen_qr(const mat *m, TYPE tolerance, unsigned int max_iter)
{
	/* l'algoritmo QR base senza shift funziona bene per matrici simmetriche 
	(autovalori reali), ma su matrici generiche con autovalori complessi coniugati 
	(come una matrice di rotazione) gli elementi sottodiagonali oscillano senza mai andare a zero, 
	consumando sempre tutte le max_iter iterazioni. 
	Tienilo a mente nei test finché non aggiungerai la riduzione di Hessenberg e lo shift di Wilkinson. */
	mat *A, *A_next, *diag;
	mat_qr *qr;
	TYPE mu, tol;
	unsigned int n, i, r, c;
	short converged = 0;
	
	if(!m){ SLAP_SET_ERR(SLAP_ERR_NULL); return NULL; }
	if(m->n_rows != m->n_cols){ SLAP_SET_ERR(SLAP_ERR_DIM); return NULL; } // ERROR!! not square matrix
	
	n = m->n_rows;
	tol = (tolerance > (TYPE)0.0) ? tolerance : SLAP_MIN_COEF;
	if(max_iter == 0) max_iter = 1000;
	
	A = mat_copy(m);
	if(!A) return NULL; // niente codice di errore???
	
	for(i=0; i<max_iter; i++){
		/* Shift di Rayleigh: mu = A[n-1, n-1] 
		aggiunge lo shift di Rayleigh ($\mu = A_{n-1, n-1}$): sottrae $\mu I$ prima della QR 
		e lo riaggiunge dopo R * Q. Questo mantiene il codice semplicissimo ma velocizza 
		nettamente la convergenza sugli autovalori reali.*/
		// + exceptional shift su diagonale nulla
		mu = A->data[(n-1)*n+(n-1)];
		if(i>0 && (i%10)==0 && SLAP_FABS(mu) <= tol) mu = SLAP_FABS(A->data[(n-1)*n+(n-2)]) + (TYPE)0.5;
		for(r=0; r<n; r++) A->data[r*n+r] -= mu;
		
		qr = mat_qr_solve(A);
		if(!qr){
			/* Se A - mu*I e' singolare, ritenta senza shift */
			for(r=0; r<n; r++) A->data[r * n + r] += mu;
			mu = (TYPE)0.0;
			qr = mat_qr_solve(A);
			if(!qr){ mat_free(A); return NULL; }
		}
		A_next = mat_mul(qr->R, qr->Q); // new A matrix for i-th step
		mat_qr_free(qr); // free used memory for QR decomposition
		mat_free(A); // avoid memory leakage
		if(!A_next) return NULL;
		A = A_next; // update A matrix for i-th step
		
		/* Ripristina lo shift: A = R*Q + mu*I */
		for(r=0; r<n; r++) A->data[r*n + r] += mu;
		
		/* Controlla la parte sotto la diagonale principale */
		converged = 1; // Assumiamo sia convergente
		// Esaminiamo solo la parte SOTTO la diagonale principale
		for(c=0; c<n-1; c++){
			for(r=c+1; r<n; r++){
				if(SLAP_FABS(A->data[r*n+c]) > tol) {
					converged = 0; // Trovato un elemento troppo grande, non ha ancora finito!
					break; 
				}
			}
			if(!converged) break;
		}

		if(converged) {
			#if SLAP_DEBUG
			printf("QR Autovalori convergenza raggiunta in %d iterazioni.\n", i+1);
			#endif
			break;
		}
	}
//	mat_print(A);
	diag = mat_get_diag(A);
	mat_free(A); // libera la memoria prima di uscire
	
	if(!diag) return NULL;
	if(!converged) SLAP_SET_ERR(SLAP_ERR_CONVERGENCE);
	else SLAP_SET_ERR(SLAP_OK);
    
	return diag;
}


#endif // SLAP_EIGEN_QR
