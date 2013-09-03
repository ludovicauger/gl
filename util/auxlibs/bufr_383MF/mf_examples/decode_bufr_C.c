////////////////////////////////////////////////////////////////////////
// Programme de decodage BUFR                                         //
//                                                                    //
// Permet de decoder tout le BUFR ou les section 0,1,2 et/ou 3        //
// Appel des procedures Fortran de libbufr.so                         //
// Lit le BUFR dans un fichier passe en argument                      //
// Si le fichier contient une entete, il la decode                    //
//                                                                    //
//  V 1.0.0 du 15/04/2008                  G.G.                       //
// Date de derniere modification :                                    //
// $Date: 2008-05-07 13:01:20 +0000 (mer., 07 mai 2008) $             //
// Derniere revision de ce fichier : $Rev: 447 $                      //
////////////////////////////////////////////////////////////////////////

#include <stdio.h>
#include <errno.h>
#include <sys/types.h>
#include <stdlib.h>
#include <string.h>
#include <unistd.h>
#include <dirent.h>
#include <signal.h>
#include <sys/stat.h>
#include <ctype.h>

#include <sys/resource.h>

#include <DbCfloat.h>
/*
#include <ClassEnteteTransmet.h>

#include <pt_proto_pretr.h>
*/
#include <pt_general.h>

// dimension du tableau KDATA
#define KDLEN                 200

// Nombre d'elements maxi dans un subset
#define KELEM                 30000

// dimension du tableau VALUES,CVALS pour le BUFR natif (8700 canaux)
#define KVALS                 4096000      // Dimension des tableaux pour le BUFR natif

#include <pt_bufrex.h>

char *Journal;
char *Argv0=(char *)"";
char travail [1024];    //texte a ecrire dans le journal ou output

#ifdef __cplusplus
extern "C" {
#endif
   int  super_stack (int *val_stack);
   void version_info_c (int , char **);
#ifdef __cplusplus
}
#endif

//void version_info (int argc, char **argv);
  extern const char ver_info[]=
 "build version      : 3.0.0\n \
  build url          : $HeadURL: http://murene/svn/Prtr/pretraitement/DECOD_BUFR/decode_bufr_C.c $\n \
  build revision     : $LastChangedRevision: 447 $\n \
  build date         : $LastChangedDate: 2008-04-10 15:21:48  +0200 (jeu., 10 avr. 2008)\n \
                       $Date: 2008-05-07 13:01:20 +0000 (mer., 07 mai 2008) $\n \
  build author       : $Author: P3G $\n \
  Les vrais auteurs  : P3G\n";
                          
int main (int argc,char *argv[])
{
  static int kva=KVALS;                // variables pour BUFREX 
  
  const 
  long il1 = LCNAMES,                 // Taille des chaines de caracteres passees au Fortran
       il2 = LCUNITS, 
       il3 = LCVALS;

  int        kel;                      // Nombre d'elements maxi par subset                               
  
  char  *cvals = NULL;                 // tableau de chaines de caracteres BUFREX 
  
  // Augmentation de la stack !!
  int StackLen = 160000000;
  super_stack ( &StackLen );
  fprintf(stderr,"---- stack à %d\n" , StackLen); 
  
  Cfloat  values[KVALS];               // Tableau des valeurs du BUFR  
  
  St_BUFR_Sec  Buf_Sec;                // Structure sections BUFR
  St_BUFR_Desc Buf_List;               // Structure Descripteurs BUFR

  int     key[JKEY];                     // section 2 locale
        
  unsigned char Buffer[JBUFL*3];       // Tableau contenant le Bufr natif  
  long          Bufr_Len_Octet;        // Taille en octets Bufr natif
                
  FILE *fp;
  struct stat bufstat;                 // info sur le fichier
  int NumMess = 0;                     // Nombre de message BUFR traites
  int RetRead = 0;                     // Code retour fonctions
  
  int optio = 0;  
  long Size_Fic = 0;                   // Taille fichier recu 

  char ligne_entete[MAX_ENTETE] = "\0"; // 1er ligne du bulletin recu
  char Ent_TTAAII[7], Ent_CCCC[5];      // TTAAii CCCC en-tete  
  int  Ent_BBB;                         // BBB en-tete
    
  char fichier[1024];                 
  
  // Arguments d'appel
  // -----------------
  
 // version_info (argc, argv);
  
  
  int IerArg = 0;
  if ( argc > 1 && argc < 4 ) {       
            IerArg = 1;
            strcpy ( fichier, argv[1] );
            //if ( strcmp (fichier,"-v" ) == 0 ) { 
            //       printVersion(argv[0]);
            //       exit (0);
            //}
            if ( argc == 3 ) {
                 optio  = atoi(argv[2]);
                 if ( optio > 3 || optio == 2 ) IerArg = 0;
           }   
  }
  if ( IerArg == 0) {
        fprintf(stdout,"** usage - %s \"fichier\" [opt] \n", argv[0]);
        fprintf(stdout,"---- fichier =  le nom du fichier BUFR\n"); 
        fprintf(stdout,"---- opt=1 pour affichage section 0, 1  et 2 \n");
        fprintf(stdout,"---- opt=3 pour affichage section 3 \n");
        //fprintf(stdout,"---- -v pour version du programme \n");
        exit(0);
  }
  // Ouverture du fichier contenant le BUFR
  // --------------------------------------
  
  if ( (fp=fopen (fichier, "r") ) == NULL ) { 
       (void) sprintf(travail,"ERREUR ouverture fichier");
       fprintf(stdout, "%s\n", travail);
       //(void) informatio (travail);
       return (-1);
  }

  // Entete transmet du bulletin recu
  // --------------------------------
  
  fgets (ligne_entete, MAX_ENTETE, fp);
  
/*********** 
  Class_EnteteTransmet Entet;

  int RetEntet;
  if ( ( RetEntet = Entet.DecEnteteTransmet ( (char *)ligne_entete ) ) < 0 ) {
         strcpy ( Ent_TTAAII, "TTAAii");
         strcpy ( Ent_CCCC, "CCCC" );
         Ent_BBB = 0;
  }
  else { 
         strcpy ( Ent_TTAAII, Entet.GetTTAAii() );
         strcpy ( Ent_CCCC, Entet.GetCCCC() );
         Ent_BBB = Entet.iGetBBB();
  } 
***********/

  fseek (fp, 0L, SEEK_SET);        // Retour au debut du fichier

  // Taille fichier fichier recu pour info
  // -------------------------------------

  if ( stat(fichier,&bufstat) < 0 ) {
         (void) sprintf(travail,"WARNING: taille fichier - stat() %d", errno);
         fprintf(stdout, "%s\n", travail);
         //(void) informatio (travail);
  }
  else Size_Fic = bufstat.st_size;
/*  
  (void) sprintf(travail,"Taille fichier = %ld Entete %s %s %d", 
                              Size_Fic, Ent_TTAAII, Ent_CCCC, Ent_BBB );
  fprintf(stdout, "\n %s\n", travail);
*/

  // ========================================================================================
  //                     Boucle sur les BUFR contenus dans le fichier
  // ========================================================================================

  do {
      // Initialisation
      // --------------

      int Ierr = 0;
      RetRead = 0;

      Bufr_Len_Octet = JBUFL*3;     
      memset( Buffer,0,JBUFL*3 );               
      for ( int i=0; i<KVALS; i++ ) values[i] = RVIND;

      // Recuperation d'un BUFR et de sa taille dans le fichier
      // ------------------------------------------------------

      if ( ( RetRead = readbufr(fp,Buffer,&Bufr_Len_Octet) ) != 0) {
         if ( RetRead == -1 ) 
            break;  // Fin de Fichier
         else { 
            sprintf(travail,"ERREUR readbufr(): %d",RetRead);
            fprintf(stderr, "%s\n", travail);
            //(void) informatio (travail);
            break;
         }
      }
      NumMess++;
      fprintf(stdout, " \n---- Message numero %d ----------\n", NumMess);
            

      // Decodage section 012 pour connaitre le nombre de subsets.
      // ---------------------------------------------------------
      
      bus012 (&Bufr_Len_Octet, Buffer,Buf_Sec.iKsup,Buf_Sec.iKsec0,
    		                   Buf_Sec.iKsec1,Buf_Sec.iKsec2,&Ierr);

      if ( Ierr != 0 ) {
           sprintf(travail,"WARNING retour BUS012: %d BUFR suivant",Ierr);
           fprintf(stderr, "%s\n", travail);
           continue;
      }
      // Affichage section 0 et 1      
      if ( optio == 1 )  {
            buprs0(Buf_Sec.iKsec0);
            buprs1(Buf_Sec.iKsec1);
            bfkey (Buf_Sec.iKsec1, Buf_Sec.iKsec2, key, Buf_Sec.iKsup, &Ierr);
            bfprs2 (Buf_Sec.iKsup, key);
            //exit (0);
            continue;
      }
      
      // Initialisation de kel en fonction des subsets
      // ---------------------------------------------           

      kel = kva / Buf_Sec.iKsup[5];                  // iKsup[5] = nombre de subsets
      if ( kel > KELEM ) kel = KELEM;
      
      // Alloc memoire
      // -------------
      int iPbAlloc=0;
      cvals = (char *) calloc (KVALS*LCVALS,sizeof(char));
      if (cvals==NULL) iPbAlloc=1;
      Buf_List.cnames = (char *) calloc (kel*LCNAMES,sizeof(char));
      if (Buf_List.cnames==NULL) iPbAlloc=1;
      Buf_List.cunits = (char *) calloc (kel*LCUNITS,sizeof(char));
      if (Buf_List.cunits==NULL) iPbAlloc=2;
      Buf_List.ktdlst = ( int *) calloc (kel,sizeof(int) );
      if (Buf_List.ktdlst==NULL) iPbAlloc=3;
      Buf_List.ktdexp = ( int *) calloc (kel,sizeof(int) );
      if (Buf_List.ktdexp==NULL) iPbAlloc=4;
    
      if (iPbAlloc != 0) {
         sprintf(travail,"ERREUR allocation memoire %d", iPbAlloc );
      	fprintf( stderr,"%s\n", travail);     	
      	exit (1);
      }
     
                        
      // Decodage du BUFR complet (BUFREX Fortran du CEP)
      // ------------------------------------------------

      bufrex ( &Bufr_Len_Octet, Buffer, Buf_Sec.iKsup, Buf_Sec.iKsec0,
    		      Buf_Sec.iKsec1, Buf_Sec.iKsec2, Buf_Sec.iKsec3, Buf_Sec.iKsec4,
               &kel, Buf_List.cnames, Buf_List.cunits, &kva,values, cvals, &Ierr,il1,il2,il3 );

      if ( Ierr != 0 ) {
           sprintf(travail,"ERREUR retour BUFREX: %d bufr suivant",Ierr);
           fprintf(stderr, "%s\n", travail);
           free (cvals); cvals = NULL;
           free (Buf_List.cnames); Buf_List.cnames = NULL;
           free (Buf_List.cunits); Buf_List.cunits = NULL;
           free (Buf_List.ktdlst); Buf_List.ktdlst = NULL;
           free (Buf_List.ktdexp); Buf_List.ktdexp = NULL;
           continue ;
      }

      // expand descripteurs
      int LeSubset = 1;
      busel2 ( &LeSubset, &kel ,&Buf_List.ktdlen ,Buf_List.ktdlst, 
       		   &Buf_List.ktdexl ,Buf_List.ktdexp , 
                Buf_List.cnames, Buf_List.cunits , &Ierr);

      // Affichage section 3 si demandee
      // -------------------------------
      if ( optio == 3 )  {
            //bus0123(&Bufr_Len_Octet,Buffer,iKsup,iKsec0,iKsec1,iKsec2,iKsec3,&Ierr);
            
            buprs3 ( Buf_Sec.iKsec3, &Buf_List.ktdlen, Buf_List.ktdlst, 
            		  &Buf_List.ktdexl, Buf_List.ktdexp, &kel, Buf_List.cnames );            
            free (cvals); cvals = NULL;
            free (Buf_List.cnames); Buf_List.cnames = NULL;
            free (Buf_List.cunits); Buf_List.cunits = NULL;
            free (Buf_List.ktdlst); Buf_List.ktdlst = NULL;
            free (Buf_List.ktdexp); Buf_List.ktdexp = NULL;
            continue;
      }

/****************************
      // CCITTA5 tableau cvals
      char ref_prod[LCVALS];
      char *pt = NULL;
      pt = (char *) cvals;        
      for (int i=0; i<iKsup[5]; i++ ) {
           memcpy ( ref_prod , pt , LCVALS );
           pt += LCVALS;
           int Ilen = strlen (ref_prod);
           while ( isspace (ref_prod[Ilen-1]) && Ilen >1 ) Ilen--;  // Sup blancs en fin de chaine
           ref_prod[Ilen] = (char) 0;
           fprintf(stdout, "ref_prod=%s=\n", ref_prod );
      } 
         
      // Nom des descripteurs      
      char Desc_Name[LCNAMES];
      char *ptc;
      ptc = (char *) cnames;
      for (int i=0; i<iKsup[4]; i++ ) {
           memcpy ( Desc_Name , ptc , LCNAMES );
           ptc = ptc + LCNAMES;
           int IlenD = strlen (Desc_Name);
           while ( isspace (Desc_Name[IlenD-1]) && IlenD >1 ) IlenD--; 
           Desc_Name[IlenD] = (char) 0;
           fprintf(stdout, "%d cnames =%s=\n", i, Desc_Name );
      }
      
      // Affichage des unites des descripteurs
      char Unite[LCUNITS];
      char *ptu;
      ptu = (char *) cunits;
      for (int i=0; i<iKsup[4]; i++ ) {
           memcpy ( Unite , ptu , LCUNITS );
           ptu = ptu + LCUNITS;
           int IlenU = strlen (Unite);
           while ( isspace (Unite[IlenU-1]) && IlenU >1 ) IlenU--; 
           Unite[IlenU] = (char) 0;
           fprintf(stdout, "%d Unite =%s=\n", i, Unite );
      }
*/          
       
      // Affichage du BUFR complet
      // -------------------------
      int ICode = 0, SubDeb = 1, Subfin = Buf_Sec.iKsup[5];
           
      bfkey ( Buf_Sec.iKsec1, Buf_Sec.iKsec2, key, Buf_Sec.iKsup, &Ierr);
      buprs0(Buf_Sec.iKsec0);
      buprs1(Buf_Sec.iKsec1);
      
      bfprs2 (Buf_Sec.iKsup, key);      
      buprt ( &ICode, &SubDeb, &Subfin, &kel, 
              Buf_List.cnames , Buf_List.cunits, cvals, &kva, values, 
              Buf_Sec.iKsup, Buf_Sec.iKsec1, &Ierr);

      // desallouer
      free (cvals); cvals = NULL;
      free (Buf_List.cnames); Buf_List.cnames = NULL;
      free (Buf_List.cunits); Buf_List.cunits = NULL;
      free (Buf_List.ktdlst); Buf_List.ktdlst = NULL;
      free (Buf_List.ktdexp); Buf_List.ktdexp = NULL;
  
  }   while ( RetRead == 0 ) ;  // fin boucle sur les BUFR du fichier
  
  
  // Fermeture fichier d'entree 
  // --------------------------

  if ( (fclose (fp)) == EOF ) {
      (void) sprintf(travail,"ERREUR Pb fclose fichier %s, errno = %d",fichier,errno);
      fprintf(stdout, "%s\n", travail);      
  }
  
  fprintf(stdout, "-------- fichier ferme %s --------------- \n", fichier);
   
  if (optio != 1) {  
       free (cvals); cvals = NULL;
       free (Buf_List.cnames); Buf_List.cnames = NULL;
       free (Buf_List.cunits); Buf_List.cunits = NULL;
       free (Buf_List.ktdlst); Buf_List.ktdlst = NULL;
       free (Buf_List.ktdexp); Buf_List.ktdexp = NULL;
  }  
}





int super_stack (int *val_stack) {
	
   char travail [1024];	//texte a ecrire dans le journal ou output
   typedef struct rlimit rlimit;
   rlimit rlimstack;

   //Augmentation de la taille de la pile a la valeur "val_stack"
   //------------------------------------------------------------
   
   getrlimit ( RLIMIT_STACK , &rlimstack );
   
   (void) sprintf(travail,"INFO valeur de la stack system: %d", rlimstack.rlim_cur);
   fprintf(stderr, "%s\n", travail);
   
   if ( rlimstack.rlim_cur < *val_stack ) {
       rlimstack.rlim_cur = *val_stack;
     
       if ( setrlimit(RLIMIT_STACK,&rlimstack) == 0 ) {;     
          (void) sprintf(travail,"INFO MAJ STACK-PILE processus: %d Octets",rlimstack.rlim_cur);
          fprintf(stderr, "%s\n", travail);
       }
       else {
    	    (void) sprintf(travail,"ERREUR MAJ stack pour %d Octets", rlimstack.rlim_cur);
    	    fprintf(stderr, "%s\n", travail);
    	    return (-1);
       }
   }
   return 0;
}
int super_stack_ (int *val_stack) {

    super_stack ( val_stack );
    return (0);
}

