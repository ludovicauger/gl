#ifndef PT_BUFREX_TEST_H_
#define PT_BUFREX_TEST_H_

#include <DbCfloat.h>

#define bufrex bufrex_
#define bus012 bus012_
#define bus0123 bus0123_
#define busel busel_
#define busel2 busel2_
#define buprs3 buprs3_
#define buprt buprt_
#define bufren bufren_
#define buexs0 buexs0_
#define bfkey bfkey_
#define buprs1 buprs1_
#define buprs0 buprs0_
#define bfprs2 bfprs2_
#define gribex gribex_
#define buxdes buxdes_

// equivalent du parameter.F
// -------------------------
#define JSUP            9        /* Dimension tableau KSUP  */
#define JSEC0           3        /* Dimension tableau KSEC0 */
#define JSEC1           40       /* Dimension tableau KSEC1 */
#define JSEC2           64       /* Dimension tableau KSEC2 */
#define JSEC3           4        /* Dimension tableau KSEC3 */
#define JSEC4           2        /* Dimension tableau KSEC4 */
#define JKEY            46       /* Dimension tableau KEY   */
#define JBUFL           512000   /* Taille maxi. BUFR  modif v310 (old=64000)  */

#define JBPW            32       /* Bit per word */
#define RVIND           1.69e38  /* Valeur manquante decodage BUFREX */
#define RVINE           1.7e38   /* Valeur manquante encodage BUFREN */ 

#define LCNAMES         64       /* Tailles des chaines de caracteres de CNAMES */
#define LCUNITS         24       /* Tailles des chaines de caracteres de CUNITS */
#define LCVALS          80       /* Tailles des chaines de caracteres de CVALS  */

// ------------------------------------------------------------------------- //
//  Prototype des fonctions utilisees dans la libbufr                        //
//  http://www.ecmwf.int/products/data/software/bufr_user_guide.pdf          //
// ------------------------------------------------------------------------- //

 typedef struct {
    int    iKsup[JSUP];                  // Info supplementaire BUFR
    int    iKsec0[JSEC0];                // Section 0
    int    iKsec1[JSEC1];                // Section 1
    int    iKsec2[JSEC2];                // Section 2
    int    iKsec3[JSEC3];                // Section 3
    int    iKsec4[JSEC4];                // Section 4
 } St_BUFR_Sec;
 
 typedef struct {
 	int ktdlen;                        // Nombre de desripteurs dans ktdlst
 	int *ktdlst;                       // Liste des desccripteur section 3
 	int ktdexl;                        // Nombre de descripteurs etendus dans ktdexp
 	int *ktdexp;                       // Liste des descripteurs etendus
 	char *cnames;                      // Description du parametre
    char *cunits;                      // Unite du parametre
 } St_BUFR_Desc;	



#ifdef __cplusplus
extern "C" {
#endif
    
    //CALL BUFREX(KBUFL,KBUFF,KSUP,KSEC0,KSEC1,KSEC2,KSEC3,KSEC4,
    //            KELEM,CNAMES,CUNITS,KVALS,VALUES,CVALS,KERR)                  
    void bufrex (long *, unsigned char *, int *, int *, int *, int *, int *, int *,
                 int *, char *, char* , int *, Cfloat *, char *, int *, 
                 long, long, long);
    
    // CALL BUFREN(KSEC0,KSEC1,KSEC2,KSEC3,KSEC4,
    //             KTDLEN,KTDLST,KDLEN,KDATA,KELEM,KVALS,
    //             VALUES,CVALS,KBUFL,KBUFF,KERR)                  
    void bufren ( int *, int *, int *, int *, int *, 
                  int *, const int *, int *, int *, int *, int *, 
                  Cfloat *, char*, long *, unsigned char *,int *, 
                  long);
                  
    // CALL BUXDES(K,KSEC1,KTDLEN,KTDLST,KDLEN,KDATA,KELEM,
    //             KTDEXL,KTDEXP,CNAMES, CUNITS,KERR)
    void buxdes (int *,int *, int *, int *, int *, int *, int *, 
                 int *,int *, char *,char *,int *, long, long);
        
    // CALL BUS012(KBUFL,KBUFF,KSUP,KSEC0,KSEC1,KSEC2,KERR)            
    void bus012 (long *,unsigned char *,int *,int *,int *, int *, int *);
    
    // CALL BUS0123(KBUFL,KBUFF,KSUP,KSEC0,KSEC1,KSEC2,KSEC3,KERR)
    void bus0123 (long *,unsigned char *,int *,int *,int *, int *, int*, int *);
     
    // CALL BUSEL(KTDLEN,KTDLST,KTDEXL,KTDEXP,KERR) 
    void busel (int *, int *, int *, int *, int *);
           
    // CALL BUSEL2(KSUBSET,KELEM,KTDLEN,KTDLST,KTDEXL,KTDEXP,CNAMES,CUNITS,KERR)
    void busel2 (int *,int *, int *, int *, int *, int *, char *, char * ,int *);
     
    // CALL BUPRT(K,KSUB1,KSUB2,KELEM,CNAMES,CUNITS,CVALS,
    //            KVALS,VALUES,KSUP,KSEC1,KERR)
    void buprt (int *,int *, int *, int *, char *, char *, char*, 
                int *, Cfloat *, int *, int *, int *); 
                                           
    void buprs0(int *);
    void buprs1(int *);
    void bfprs2(int *,int *);
    void buprs3(int *, int *, int *, int *, int *, int *,char * );
    void buexs0 (long *,unsigned char *, int *, int *, int *);
    void bfkey ( int *, int *, int *, int *, int *); 

                           
    long readbufr ( FILE *, unsigned char *, long *);
        
    //CALL GRIBEX(KSEC0,KSEC1,KSEC2,PSEC2,KSEC3,PSEC3,KSEC4,
    //            PSEC4,KLENP,KGRIB,KLENG,KWORD,HOPER,KRET)                  
    void gribex ( int *, int *, int *, Cfloat *, int *, Cfloat *, int *,
                 Cfloat *, int *, int *,int *, int *,  char *, int *);

#ifdef __cplusplus
}
#endif



#endif /*PT_BUFREX_TEST_H_*/
