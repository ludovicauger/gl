        SUBROUTINE PROLECLFI(INUMER,IMAX,JMAX,IDATE)
 
! ***** SUBROUTINE  LISANT UN FICHIER LFI 
!
!       BUT.
!      ------
!
! 	CETTE SUBROUTINE LIT UN FICHIER  LFI 
!                  
!
!       METHODE.
!     ------------
!
!        LECTURE  DU FICHIER LFI  DE LA DATE
!
!      REMARQUE.
!    ----------------
!     
!
!
!
!        SOUS PROGRAMMES EXTERNES
!     ------------------------------
!        lfilec,fanion,facile,faitou,lficas,lfilaf,lfinfo,lfifer,lfilas
!
!        REFERENCE.
!     --------------
!
!
!        AUTEUR.
!        --------
!
!        Jean-Marc AUDOIN  CNRM/GMAP/COOPE  17/02/2006
!
!
!        MODIFICATIONS.
!        --------------
!------------------------------------------------------------------
!
        IMPLICIT NONE
!                         Nb de bits pour les entiers 64 sur FA	
         INTEGER,PARAMETER  :: JPINTLEN=8
         
         INTEGER, PARAMETER :: JPDBLE = 8, JPDBLR = 8
!                                Fichier d'entree
         INTEGER, PARAMETER :: JPLTAB = 350
         INTEGER, PARAMETER :: JPLFTX =512
         INTEGER, PARAMETER :: JPLSTX =7  
!
        INTEGER  :: INUMER	
	INTEGER  :: INIMES=1
        INTEGER  :: IBARP=1
	INTEGER  :: IREP,IBARI,ILGA,IPOSEX
        INTEGER  :: INBARI,INBARP,ILONG
	INTEGER  :: IMAX,JMAX 
	INTEGER  :: JI,JJ
        LOGICAL  ::  LLNOMM, LLERFA, LLIMST
        LOGICAL  ::  LLOUT		

	CHARACTER (LEN=16)   :: CADRE
      CHARACTER CLNOMF*(JPLFTX), CLOPER*4
      CHARACTER*(JPLSTX) CLSTTO
!    Interface 64 bits avec l' auxilaire  :  
       INTEGER(KIND=JPINTLEN) IDATE_64(JPLTAB)	
       REAL    :: ZTAMP(JPLTAB)
       INTEGER    ::IDATE(11)
	
       INTEGER (KIND=JPDBLE) ITAB (JPLTAB)
!        	
        INTEGER  :: IN
 
! 
        INTEGER              :: KULOUT=6

!  
        WRITE(KULOUT,*) ' -----------------------------'
        WRITE(KULOUT,*)  '  LECTURE UNITE         ',INUMER
        WRITE(KULOUT,*) ' -----------------------------'
!       
!       INITIALISATION
!
      DO  JI=1,JPLTAB
      ITAB(JI)=0
      ENDDO
      IDATE=0
 
      LLNOMM=.FALSE.
      CLNOMF="TOTO"
      CLSTTO="OLD"
      LLERFA=.FALSE.
      LLIMST=.FALSE.
      INIMES=2
      INBARP=2
      CALL LFIOUV (IREP,INUMER,LLNOMM,CLNOMF,CLSTTO,LLERFA,LLIMST,
     &               INIMES,INBARP,INBARI)
!
!       CALL LFILAF (IREP,INUMER,.TRUE.)
!
     
         CALL LFINFO(IREP,INUMER,'IMAX',ILONG,IPOSEX)
         CALL LFILEC (IREP,INUMER,'IMAX',ITAB,ILONG)
            IMAX=INT(ITAB(ILONG))
!  
         CALL LFINFO(IREP,INUMER,'JMAX',ILONG,IPOSEX)
         CALL LFILEC (IREP,INUMER,'JMAX',ITAB,ILONG)
            JMAX=INT(ITAB(ILONG))
!         
        CALL LFINFO (IREP,INUMER,'DTCUR%TDATE',ILONG,IPOSEX)
        CALL LFILEC (IREP,INUMER,'DTCUR%TDATE',IDATE_64,ILONG)

        IDATE(1:3)=INT(IDATE_64(ILONG-2:ILONG))

        CALL LFINFO (IREP,INUMER,'DTCUR%TIME',ILONG,IPOSEX)
        CALL LFILEC (IREP,INUMER,'DTCUR%TIME',ZTAMP,ILONG)
        IDATE(7)=NINT(ZTAMP(ILONG)/3600.)
!              attention NINT au lieu de INT on arrondit au dessus 

        WRITE(KULOUT,*) '---------------------------------------'
        WRITE(KULOUT,*) ' DATE LUE SUR LE FICHIER A TRAITER'
        WRITE(KULOUT,*) (IDATE(JJ),JJ=1,7)
        WRITE(KULOUT,*) '---------------------------------------'
!
        RETURN 
!
 
1001    WRITE(KULOUT,*) ' ERREEEEEEEEEUUUUUUUUURRR FICHIER '
        WRITE(KULOUT,*) ' IREP = ',IREP
        STOP 777
        END
