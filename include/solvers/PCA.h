/*
	Principal Component Analysis (PCA) via Thin SVD

	Dato un dataset X (N x p) con N osservazioni (righe) e p feature (colonne):
		1. Centratura (e opzionale standardizzazione z-score) -> X_norm
		2. Thin SVD: X_norm = U * diag(S) * V^T
		3. Componenti principali (loadings): prime r colonne di V (p x r)
		4. Varianze spiegate (autovalori):   lambda_j = S_j^2 / (N - 1)
		5. Proiezione (scores):              Z = X_norm * V_r  (M x r)
		6. Ricostruzione:                    X_hat = (Z * V_r^T) * scale + mean
	
	dipende da mat_svd, mat_svd_solve e mat_svd_free
	
	100% ANSI C89: dichiarazioni a inizio blocco, compatibile anche con compilatori 
	datati/DOS come il resto della libreria.   
	
	Zero allocazioni intermedie in transform e inverse_transform: i prodotti matriciali 
	sono eseguiti inline con cicli cache-friendly in ordine row-major, in linea con mat_mul.   
	
	Gestione sicura delle feature costanti: se una colonna ha deviazione standard nulla 
	durante la standardizzazione, la scala viene impostata a 1.0 evitando divisioni per 
	zero o NaN.
	
	Segno deterministico: normalizzazione convenzionale del segno degli autovettori.
*/
#ifndef SLAP_PCA
#define SLAP_PCA


typedef struct _mat_pca {
	unsigned int n_samples;         /* N: numero di campioni usati nel fit */
	unsigned int n_features;        /* p: numero di variabili originali */
	unsigned int n_components;      /* r: numero di componenti mantenute */
	short standardized;             /* 0 = covarianza (centratura), 1 = correlazione (z-score) */
	mat *mean;                      /* 1 x p: media di ciascuna feature */
	mat *scale;                     /* 1 x p: dev. std. di ciascuna feature (1.0 se standardized == 0) */
	mat *components;                /* p x r: assi principali / autovettori (uno per colonna) */
	mat *explained_variance;        /* r x 1: autovalori lambda_j = sigma_j^2 / (N - 1) */
	mat *explained_variance_ratio;  /* r x 1: lambda_j / total_variance */
	TYPE total_variance;            /* Varianza totale del dataset (somma di tutti gli autovalori) */
} mat_pca;


/*
 * Libera tutta la memoria associata al modello PCA.
 */
void mat_pca_free(mat_pca *pca)
{
	if (pca) {
		if (pca->mean)                     mat_free(pca->mean);
		if (pca->scale)                    mat_free(pca->scale);
		if (pca->components)               mat_free(pca->components);
		if (pca->explained_variance)       mat_free(pca->explained_variance);
		if (pca->explained_variance_ratio) mat_free(pca->explained_variance_ratio);
		free(pca);
	}
}


/*
 * Funzione ausiliaria interna: rende deterministico il segno di ciascuna
 * colonna di components (p x r), imponendo che l'elemento con massimo
 * valore assoluto in ogni colonna sia positivo.
 */
static void slap_pca_fix_signs_(mat *components)
{
	unsigned int p, r, i, j, max_row;
	TYPE max_abs, val;

	p = components->n_rows;
	r = components->n_cols;

	for(j=0; j<r; j++){
		max_row = 0;
		max_abs = SLAP_FABS(components->data[j]);

		for(i=1; i<p; i++){
			val = SLAP_FABS(components->data[i * r + j]);
			if(val>max_abs){
				max_abs = val;
				max_row = i;
			}
		}

		/* Se l'elemento dominante e' negativo, invertiamo l'intera colonna */
		if(components->data[max_row*r+j] < (TYPE)0.0){
			for(i=0; i<p; i++) components->data[i*r+j] = -components->data[i*r+j];
		}
	}
}


/*
 * Addestra (fit) un modello PCA sui dati X (N x p).
 *
 * Parametri:
 *   X            : matrice dei dati (N righe = campioni, p colonne = feature).
 *                  Richiede N >= 2 e p >= 1.
 *   n_components : numero r di componenti principali da mantenere.
 *                  Se 0, mantiene automaticamente tutte le min(N, p) componenti.
 *                  Se > min(N, p), fallisce impostando SLAP_ERR_DIM.
 *   standardize  : se 0, applica solo centratura (PCA su matrice di covarianza).
 *                  se != 0, applica z-score (PCA su matrice di correlazione).
 *
 * Restituisce:
 *   Puntatore a mat_pca allocato dinamicamente, oppure NULL in caso di errore.
 */
mat_pca* mat_pca_fit(const mat *X, unsigned int n_components, short standardize)
{
	mat_pca *pca;
	mat *X_norm;
	mat_svd *svd;
	unsigned int n, p, k_max, r, i, j;
	TYPE inv_n, inv_dof, diff, sum_sq, std_val, sigma, var_j, total_var;

	if(!X){ SLAP_SET_ERR(SLAP_ERR_NULL); return NULL; }
	/* Servono almeno 2 campioni per definire la varianza campionaria (N - 1 > 0) */
	if(X->n_rows<2 || X->n_cols==0){ SLAP_SET_ERR(SLAP_ERR_DIM); return NULL; }

	n = X->n_rows;
	p = X->n_cols;
	k_max = MIN(n, p);

	if(n_components == 0) r = k_max;
	else if(n_components > k_max){ SLAP_SET_ERR(SLAP_ERR_DIM); return NULL; }
	else r = n_components;

	/* Allocazione struttura modello */
	pca = (mat_pca *)malloc(sizeof(mat_pca));
	if(!pca){ SLAP_SET_ERR(SLAP_ERR_MEM); return NULL; }
	pca->n_samples    = n;
	pca->n_features   = p;
	pca->n_components = r;
	pca->standardized = (standardize != 0) ? 1 : 0;
	pca->mean                     = NULL;
	pca->scale                    = NULL;
	pca->components               = NULL;
	pca->explained_variance       = NULL;
	pca->explained_variance_ratio = NULL;
	pca->total_variance           = (TYPE)0.0;

	pca->mean                     = mat_new(1, p);
	pca->scale                    = mat_new(1, p);
	pca->components               = mat_new(p, r);
	pca->explained_variance       = mat_new(r, 1);
	pca->explained_variance_ratio = mat_new(r, 1);
	X_norm                        = mat_new(n, p);

	if(!pca->mean || !pca->scale || !pca->components ||
	    !pca->explained_variance || !pca->explained_variance_ratio || !X_norm){
		mat_free(X_norm);
		mat_pca_free(pca);
		return NULL;
	}

	/* 1. Calcolo della media per colonna (scansione row-major cache-friendly) */
	for(i=0; i<n; i++){
		for(j=0; j<p; j++){
			pca->mean->data[j] += X->data[i * p + j];
		}
	}
	inv_n = (TYPE)1.0 / (TYPE)n;
	for(j=0; j<p; j++) pca->mean->data[j] *= inv_n;

	/* 2. Calcolo deviazione standard (se richiesta) e costruzione di X_norm */
	inv_dof = (TYPE)1.0 / (TYPE)(n - 1);

	if(pca->standardized){
		/* Accumulo della somma dei quadrati degli scarti */
		for(j=0; j<p; j++){
			sum_sq = (TYPE)0.0;
			for(i=0; i<n; i++){
				diff = X->data[i*p+j] - pca->mean->data[j];
				sum_sq += diff * diff;
			}
			std_val = SLAP_SQRT(sum_sq * inv_dof);
			/* Protezione contro feature costanti (varianza ~ 0) */
			pca->scale->data[j] = (std_val > SLAP_MIN_COEF) ? std_val : (TYPE)1.0;
		}
	}else{
		for(j=0; j<p; j++) pca->scale->data[j] = (TYPE)1.0;
	}

	/* Popolamento di X_norm: (X_{i,j} - mean_j) / scale_j */
	for(i=0; i<n; i++){
		for(j=0; j<p; j++){
			X_norm->data[i*p+j] = (X->data[i*p+j] - pca->mean->data[j]) / pca->scale->data[j];
		}
	}

	/* 3. Decomposizione ai valori singolari Thin SVD: X_norm = U * diag(S) * V^T */
	svd = mat_svd_solve(X_norm);
	mat_free(X_norm); /* X_norm non serve piu' */
	if(!svd){ mat_pca_free(pca); return NULL; } /* slap_errno e' gia' stato impostato da mat_svd_solve */

	/* 4. Calcolo della varianza totale su TUTTI i k_max valori singolari */
	total_var = (TYPE)0.0;
	for(j=0; j<k_max; j++){
		sigma = svd->S->data[j];
		total_var += (sigma * sigma) * inv_dof;
	}
	pca->total_variance = total_var;

	/* 5. Estrazione delle prime r componenti da V (p x k_max) e delle varianze */
	for(i=0; i<p; i++){
		for(j=0; j<r; j++){
			pca->components->data[i*r+j] = svd->V->data[i*k_max+j];
		}
	}

	for(j=0; j<r; j++){
		sigma = svd->S->data[j];
		var_j = (sigma * sigma) * inv_dof;
		pca->explained_variance->data[j] = var_j;
		if(total_var > SLAP_ALMOST_ZERO){
			pca->explained_variance_ratio->data[j] = var_j / total_var;
		}else{
			pca->explained_variance_ratio->data[j] = (TYPE)0.0;
		}
	}

	mat_svd_free(svd);

	/* 6. Convenzione deterministica del segno sugli autovettori */
	slap_pca_fix_signs_(pca->components);

	SLAP_SET_ERR(SLAP_OK);
	return pca;
}


/*
 * Proietta i dati X (M x p) nello spazio delle componenti principali.
 * Restituisce la matrice degli scores Z (M x r):
 *     Z = ((X - mean) / scale) * components
 *
 * Non alloca matrici temporanee intermedie; il ciclo j -> c e' ottimizzato
 * per l'accesso sequenziale in memoria row-major.
 */
mat* mat_pca_transform(const mat_pca *pca, const mat *X)
{
	mat *Z;
	unsigned int m, p, r, i, j, c;
	TYPE val;

	if(!pca || !X || !pca->mean || !pca->scale || !pca->components){
		SLAP_SET_ERR(SLAP_ERR_NULL);
		return NULL;
	}
	if(X->n_cols != pca->n_features){
		SLAP_SET_ERR(SLAP_ERR_DIM);
		return NULL;
	}

	m = X->n_rows;
	p = pca->n_features;
	r = pca->n_components;

	Z = mat_new(m, r); /* calloc azzera tutti gli elementi */
	if(!Z) return NULL;

	for(i=0; i<m; i++){
		for(j=0; j<p; j++){
			val = (X->data[i*p+j] - pca->mean->data[j]) / pca->scale->data[j];
			if(SLAP_FABS(val) < SLAP_ALMOST_ZERO) continue;
			for(c=0; c<r; c++){
				Z->data[i*r+c] += val * pca->components->data[j*r+c];
			}
		}
	}

	SLAP_SET_ERR(SLAP_OK);
	return Z;
}


/*
 * Ricostruisce i dati nello spazio originale a partire dagli scores Z (M x r):
 *     X_hat = (Z * components^T) * scale + mean
 *
 * Restituisce una matrice M x p.
 */
mat* mat_pca_inverse_transform(const mat_pca *pca, const mat *Z)
{
	mat *X_hat;
	unsigned int m, p, r, i, j, c;
	TYPE sum;

	if(!pca || !Z || !pca->mean || !pca->scale || !pca->components){
		SLAP_SET_ERR(SLAP_ERR_NULL);
		return NULL;
	}
	if(Z->n_cols != pca->n_components){
		SLAP_SET_ERR(SLAP_ERR_DIM);
		return NULL;
	}

	m = Z->n_rows;
	p = pca->n_features;
	r = pca->n_components;

	X_hat = mat_new(m, p);
	if(!X_hat) return NULL;

	for(i=0; i<m; i++){
		for(j=0; j<p; j++){
			sum = (TYPE)0.0;
			/* Entrambe le righe (i di Z, j di components) sono contigue in memoria */
			for(c=0; c<r; c++){
				sum += Z->data[i*r+c] * pca->components->data[j*r+c];
			}
			X_hat->data[i*p+j] = sum * pca->scale->data[j] + pca->mean->data[j];
		}
	}

	SLAP_SET_ERR(SLAP_OK);
	return X_hat;
}


/*
 * Utility: restituisce il numero minimo di componenti principali necessarie
 * per spiegare almeno una frazione `target_ratio` (in (0, 1]) della varianza totale.
 * Utile dopo aver eseguito mat_pca_fit(X, 0, standardize) per esplorare lo spettro.
 */
unsigned int mat_pca_components_for_variance(const mat_pca *pca, TYPE target_ratio)
{
	unsigned int j;
	TYPE cumsum = (TYPE)0.0;

	if(!pca || !pca->explained_variance_ratio){
		SLAP_SET_ERR(SLAP_ERR_NULL);
		return 0;
	}
	if(target_ratio <= (TYPE)0.0){ SLAP_SET_ERR(SLAP_OK); return 1; }

	for(j=0; j<pca->n_components; j++){
		cumsum += pca->explained_variance_ratio->data[j];
		if(cumsum >= target_ratio){ SLAP_SET_ERR(SLAP_OK); return j+1; }
	}

	SLAP_SET_ERR(SLAP_OK);
	return pca->n_components;
}


/*
 * Utility: calcola l'errore quadratico medio (MSE) di ricostruzione tra
 * la matrice originale X e la sua ricostruzione X_hat (entrambe M x p).
 */
TYPE mat_pca_reconstruction_mse(const mat *X, const mat *X_hat)
{
	unsigned int total, i;
	TYPE diff, sum_sq = (TYPE)0.0;

	if(!X || !X_hat){ SLAP_SET_ERR(SLAP_ERR_NULL); return (TYPE)-1.0; }
	if(X->n_rows != X_hat->n_rows || X->n_cols != X_hat->n_cols){
		SLAP_SET_ERR(SLAP_ERR_DIM);
		return (TYPE)-1.0;
	}

	total = X->n_rows * X->n_cols;
	for(i=0; i<total; i++){
		diff = X->data[i] - X_hat->data[i];
		sum_sq += diff * diff;
	}

	SLAP_SET_ERR(SLAP_OK);
	return sum_sq / (TYPE)total;
}


#endif /* SLAP_PCA */
