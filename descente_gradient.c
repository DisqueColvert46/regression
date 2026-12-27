#include <stdio.h>

void aTransposeeFoisA(int ligne, int colonne, float* matriceA, float* sortie) { // La matrice sortie doit être une matrice carrée de taille le nombre de colonnes de A
	for (int i = 0;i < colonne; i++) {
		for (int j = 0; j < colonne; j++) {
			sortie[i*colonne+j] = 0;
			for (int k = 0; k < ligne; k++) { // Formule du produit matriciel
				sortie[i*colonne+j] += matriceA[k*colonne+i]*matriceA[k*colonne+j];
			}
		}
	}
}

void produitMatriciel(int ligneA, int colonneA, float* matriceA, int ligneB, int colonneB, float* matriceB, float* sortie) { // La matrice sortie doit être une matrice de dimension : nombre de ligne de A, nombre de colonne de B)
	// On doit avoir colonneA == ligneB pour que le produit matriciel soit défini
	for (int i = 0;i < ligneA; i++) {
		for (int j = 0; j < colonneB; j++) {
			sortie[i*colonneB+j] = 0;
			for (int k = 0; k < colonneA; k++) { // Formule du produit matriciel
				sortie[i*colonneB+j] += matriceA[i*colonneA+k]*matriceB[k*colonneB+j];
			}
		}
	}
}

void aTransposeeY(int ligneA, int colonneA, float* matriceA, int colonneY, float* matriceY, float* sortie) {
	//Renvoie le produit de A transposée et Y (pour éviter de calculer la transposée puis le produit matriciel en deux étapes)
	//On doit avoir ligneY = ligneA
	for (int i = 0;i < colonneA; i++) { // colonneA représente le nombre de ligne de A transposée
		for (int j = 0; j < colonneY; j++) {
			sortie[i*colonneY+j] = 0;
			for (int k = 0; k < ligneA; k++) { // Formule du produit matriciel, ligneA représente le nombre de colonne de A transposée
				sortie[i*colonneY+j] += matriceA[k*colonneA+i]*matriceY[k*colonneY+j];
			}
		}
	}
}

void df(int dim, float* aTa, float* aTy, float* x_k, float* sortie) { //Le gradient de norme2(AX-B) en X est donné par 2*(A transposée)*A*X - (A transposée)*B
	produitMatriciel(dim, dim, aTa, dim, 1, x_k, sortie);
	for (int i = 0; i < dim; i++) {
		sortie[i] = 2.0f * (sortie[i] - aTy[i]);
	}
}

float norme2(int dim, float* x_k) { // Calcul de la norme au carré d'un vecteur x_k de dimension dim
	float n = 0;
	for (int i = 0; i < dim; i++) {
		n = n + x_k[i]*x_k[i];
	}
	return n; 
}

float variance(int dim, float* tab) { // Calcul la variance de ce tableau de valeur
	float moyenne = 0;
	for (int i = 0; i < dim; i++) {
		moyenne = moyenne + tab[i];
	}
	moyenne = moyenne / dim;
	float n = 0;
	for (int i = 0; i < dim; i++) {
		float elt = tab[i]-moyenne;
		n = n + elt*elt;
	}
	return n;
}


int descente(int dim, float* aTa, float* aTy, float eta, float eps, float* x_k) {
	int stop = 0; // On arrête si le programme dure trop longtemps
	int resultat = 0; // 0 -> pas fini, 1 -> fini
	float prec[10] = {0, 10, 20, 30, 40, 50, 60, 70, 80, 90}; // Il s'agit d'un tableau qui contiendra à tout instant les 10 dernières normes du gradient df. Si il stagne, on arrête
	while (stop < 100000000 && resultat == 0) {
		float gradX[dim];
		df(dim, aTa, aTy, x_k, gradX);
		float n = norme2(dim, gradX);
		if (variance(10,prec) < eps) {
			resultat = 1;
		} else {
			prec[stop % 10] = norme2(dim,gradX); // Si le gradient évolue toujours significativement, on actualise prec
			for (int i = 0;i < dim; i++) {
				x_k[i] = x_k[i] - eta * gradX[i];
			}
		}
		stop = stop + 1;
	}
	return resultat;
}


int main(int argc, char *argv[])
{
	float y[100] = {100, 99, 98, 99, 98, 98, 96, 96, 97, 95, 98, 91, 92, 90, 94, 85, 86, 87, 89, 88, 85, 90, 81, 86, 90, 89, 99, 77, 81, 71, 70, 69, 98, 93, 70, 81, 72, 66, 62, 72, 100, 70, 69, 66, 92, 70, 55, 64, 64, 53, 98, 63, 64, 66, 48, 82, 61, 79, 45, 59, 72, 65, 65, 60, 46, 94, 51, 37, 98, 77, 84, 47, 83, 84, 66, 80, 61, 23, 58, 79, 60, 37, 29, 99, 51, 34, 42, 58, 14, 88, 54, 25, 54, 50, 66, 19, 44, 26, 42, 90};
	float x[200];
	for (int i = 0; i < 100; i++) {
		x[2*i] = i;
		x[2*i+1] = 1;
	}
	float s[2];
	int ligneY = 100;
	int colonneY = 1;
	int ligneX = 100;
	int colonneX = 2;
	float eta = 0.000001f; // Notre valeur de pas d'approximation x_(k+1) = x_k - eta*grad(x_k)
	float eps = 0.1f; // La marge d'erreur acceptée pour supposer que le gradient ne varie plus
	float aTa[colonneX*colonneX];
	aTransposeeFoisA(ligneX, colonneX, x, aTa);
	float aTy[colonneX * colonneY];
	aTransposeeY(ligneX, colonneX, x, colonneY, y, aTy);
	float x_k[colonneX];
	for (int i = 0; i < colonneX; i++) {
		x_k[i] = 0;
	}
	int r = descente(colonneX, aTa, aTy, eta, eps, x_k);
	printf("Convergence %d  :  ",r);
	printf("On a (%f, %f)",x_k[0],x_k[1]);
}