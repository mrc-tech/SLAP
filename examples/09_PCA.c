/*
Questo breve programma verifica il funzionamento della PCA su un dataset 
$6 \times 3$ in cui le variabili sono fortemente correlate lungo una 
direzione principale: riduce da 3 a 2 dimensioni, stampa la varianza 
spiegata e misura l'errore di ricostruzione.
*/
#include <stdio.h>
#include "../include/SLAP.h" /* Assicurati di aver incluso PCA.h dopo SVD.h */

int main(void)
{
	/* Dataset 6 x 3: feature 2 e' quasi una combinazione lineare delle prime due */
	static TYPE raw_data[] = {
		2.5, 2.4, 5.0,
		0.5, 0.7, 1.3,
		2.2, 2.9, 5.2,
		1.9, 2.2, 4.1,
		3.1, 3.0, 6.1,
		2.3, 2.7, 4.9
	};

	mat *X, *Z, *X_rec;
	mat_pca *pca_full, *pca_2d;
	unsigned int k95;
	TYPE mse;

	X = mat_init(6, 3, raw_data);
	if (!X) return 1;

	/* 1. Analisi esplorativa con tutte le componenti (n_components = 0) */
	pca_full = mat_pca_fit(X, 0, 0); /* 0 = solo centratura (covarianza) */
	if (!pca_full) {
		printf("Errore PCA fit: %d\n", slap_errno);
		mat_free(X);
		return 1;
	}

	printf("Varianza spiegata (autovalori):\n");
	mat_print(pca_full->explained_variance);

	printf("\nRapporto di varianza spiegata:\n");
	mat_print(pca_full->explained_variance_ratio);

	k95 = mat_pca_components_for_variance(pca_full, (TYPE)0.95);
	printf("\nComponenti necessarie per >= 95%% della varianza: %u\n", k95);
	mat_pca_free(pca_full);

	/* 2. Riduzione dimensionale a r = 2 componenti */
	pca_2d = mat_pca_fit(X, 2, 0);
	if (!pca_2d) {
		mat_free(X);
		return 1;
	}

	printf("\nAssi principali (colonne = autovettori, 3 x 2):\n");
	mat_print(pca_2d->components);

	/* 3. Proiezione nello spazio ridotto (6 x 2) */
	Z = mat_pca_transform(pca_2d, X);
	printf("\nDati proiettati Z (6 x 2):\n");
	mat_print(Z);

	/* 4. Ricostruzione nello spazio originale (6 x 3) */
	X_rec = mat_pca_inverse_transform(pca_2d, Z);
	printf("\nDati ricostruiti X_hat (6 x 3):\n");
	mat_print(X_rec);

	mse = mat_pca_reconstruction_mse(X, X_rec);
	printf("\nMSE di ricostruzione: " SLAP_FORMAT "\n", mse);

	/* Pulizia memoria */
	mat_free(X);
	mat_free(Z);
	mat_free(X_rec);
	mat_pca_free(pca_2d);

	return 0;
}
