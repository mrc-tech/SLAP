#ifndef SLAP_UTILS // non so se viene chiamato piu' volte
#define SLAP_UTILS

#include <stdio.h> // per "FILE"


mat* mat_fromfile(FILE *f)
{
	mat *m;
	unsigned int r, c;
	unsigned int num_rows = 0, num_cols = 0;
	
	if(!f){ SLAP_FAIL(SLAP_ERR_NULL, "mat_fromfile", "FILE pointer is NULL"); return NULL; }
	if(fscanf(f, "%u %u", &num_rows, &num_cols) != 2){
		SLAP_FAIL(SLAP_ERR_PARSE, "mat_fromfile", "failed to read matrix dimensions");
		return NULL;
	}
	
	m = mat_new(num_rows, num_cols);
	if(!m) return NULL;
	
	for(r=0; r<m->n_rows; r++){
		for(c=0; c<m->n_cols; c++){
			if (fscanf(f, SLAP_FORMAT, &m->data[r * m->n_cols + c]) != 1) {
				mat_free(m);
				SLAP_FAIL(SLAP_ERR_PARSE, "mat_fromfile", "unexpected EOF or invalid number");
				return NULL;
			}
		}
	}
	
	SLAP_SUCCESS();
	return m;
}


mat* mat_fromfilename(const char *file)
{
	mat *m;
	FILE *m_file;

	if(!file){ SLAP_FAIL(SLAP_ERR_NULL, "mat_fromfilename", "filename is NULL"); return NULL; }
	m_file = fopen(file, "r");
	if(!m_file){ SLAP_FAIL(SLAP_ERR_IO, "mat_fromfilename", "cannot open file"); return NULL; }
	
	m = mat_fromfile(m_file);
	
	fclose(m_file);
	return m;
}

#endif // SLAP_UTILS
