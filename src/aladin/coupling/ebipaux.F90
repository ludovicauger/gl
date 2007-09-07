SUBROUTINE EBIPAUX(PGTF,PFBUF,KFIELDS,KLENGTF,KLENBUF,KENDROWL,&
 & KENDM,LDBIX,KSTAGTF,KPROCL,KSTAGT0B,KPNTGTB1)  

!**** *EBIPAUX* - Control routine for biperiodization of auxiliary fields
!                 (used for d3 variable in NHS)

!     Purpose.    
!     --------
!        Calls ESPLIN for cubic spline biperiodization of auxiliary 
!        fields (in x direction in grid point space before direct 
!        transformations when we have access to the whole row for 
!        a given latitude, and in y direction in Fourier space after 
!        transposition when we have access to all latitudes for a 
!        given zonal wave number m).

!**   Interface.
!     ----------
!        *CALL* *EBIPAUX(...)
!        Explicit arguments :
!        --------------------
!        PGTF - buffer in GP (containing whole rows for latitudes)
!        PFBUF - buffer in FS (containg whole columns for wave numbers)
!        KFIELDS - number of fields to be processed (NFLEVG*number 
!               of auxiliary variables in x direction (in GP) and 
!               2*NFLEVL*number of auxiliary variables in y direction 
!               (in FS))
!        KENDROWL - number of rows to be processed
!        KENDM - number of wave numbers to be processed
!        LDBIX - .T. for periodization in x direction

!     Method.
!     -------
!        This routine is passed as an external to the transform package
!        when calling EDIR_TRANS. Inside the transform package the 
!        routine is invoked from routines EFTDIR_CTL and ELTDIR_CTL. 

!     Author.
!     -------
!        P. Smolikova

!     Modifications.
!     --------------
!        Original : 02-03-31
!        M.Hamrud      01-Oct-2003 CY28 Cleaning
!        R.ZAABOUL     08-Dec-2003 Standard norme for ESPLIN

!     ------------------------------------------------------------------

USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK

USE YOMDIM   , ONLY : NDLON, NDLUNG, NDLUXG, NDLUXL, NDGLG, &
 & NDGUNG, NDGUXG  
USE YOMMP    , ONLY : MYSETB, NPTRFLOFF
USE YOMGEM   , ONLY : NLOEN
USE YOMCT0   , ONLY : NPROC

IMPLICIT NONE

! Dummy arguments
INTEGER(KIND=JPIM),INTENT(IN)    :: KFIELDS 
INTEGER(KIND=JPIM),INTENT(IN)    :: KLENGTF 
INTEGER(KIND=JPIM),INTENT(IN)    :: KLENBUF 
INTEGER(KIND=JPIM),INTENT(IN)    :: KENDROWL 
INTEGER(KIND=JPIM),INTENT(IN)    :: KENDM 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PGTF(KFIELDS,KLENGTF) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PFBUF(KLENBUF) 
LOGICAL           ,INTENT(IN)    :: LDBIX 
INTEGER(KIND=JPIM),INTENT(IN)    :: KSTAGTF(KENDROWL) 
INTEGER(KIND=JPIM),INTENT(IN)    :: KPROCL(NDGLG) 
INTEGER(KIND=JPIM),INTENT(IN)    :: KSTAGT0B(NPROC) 
INTEGER(KIND=JPIM),INTENT(IN)    :: KPNTGTB1(KENDM,NDGLG) 
! Local variables
REAL(KIND=JPRB)    :: ZWORKG(NDLON,1,1)
REAL(KIND=JPRB)    :: ZWORKM(1,1,NDGLG)
!* Rashyd : Ajout de ZZERO
REAL(KIND=JPRB)    :: ZZERO
INTEGER(KIND=JPIM) :: ISTA, ISTART, IDLSM, ILEN1, ILEN2, IDGSA, IDGEN, &
 & IPROC, JGL, JJ, JI, JMLOC  
INTEGER(KIND=JPIM) :: ISTA_(NDGLG)  
REAL(KIND=JPRB) :: ZHOOK_HANDLE

#include "esplin.intfb.h"

!* Rashyd : Initialisation de ZZERO
ZZERO=0.0_JPRB

IF (LHOOK) CALL DR_HOOK('EBIPAUX',0,ZHOOK_HANDLE)
IF (LDBIX) THEN

!$OMP parallel do private(JJ,ZWORKG,ISTA,ILEN1,ILEN2,IDGSA,IDGEN,ISTART,IDLSM)

  DO JGL=1,KENDROWL ! cycle over latitudes

    ISTA=KSTAGTF(JGL)
    ILEN1=NDLUXL(NPTRFLOFF+JGL,MYSETB)
    ILEN2=NLOEN(JGL)

    IDGSA=1
    IDGEN=1
    ISTART=1
    IDLSM=NDLON

    DO JJ=1,KFIELDS
      ZWORKG(      1:ILEN1,1,1) = PGTF(JJ,ISTA+1:ISTA+ILEN1)
      ZWORKG(ILEN1+1:     ,1,1) = 0.0_JPRB


!* Rashyd : Ajout de ZZERO
      
!cdir nexpand(esplin)
      CALL ESPLIN(NDLUNG,NDLON,1,1,NDLUXG,1,ISTART,IDLSM,IDGSA, &
       & IDGEN,1,ZWORKG,ZZERO,.TRUE.,.FALSE.)  
       
       PGTF(JJ,ISTA+1:ISTA+ILEN2) = ZWORKG(1:ILEN2,1,1)
    ENDDO

  ENDDO ! cycle over latitudes
!$OMP end parallel do
ELSE
!$OMP parallel do private(JGL,JJ,IPROC,ISTA,ZWORKM,IDGSA,IDGEN,ISTART,IDLSM,ISTA_)
  DO JMLOC=1,KENDM ! cycle over local wave number on this PE

    IDGSA=1
    IDGEN=NDGLG
    ISTART=1
    IDLSM=1

    DO JGL=1,NDGLG ! cycle over latitudes
      IPROC=KPROCL(JGL)
      ISTA_(JGL)=(KSTAGT0B(IPROC) + KPNTGTB1(JMLOC,JGL))*KFIELDS
    ENDDO
    
    DO JJ=1,KFIELDS

      DO JGL=1,NDGLG ! cycle over latitudes
        ZWORKM(JGL,1,1)=PFBUF(ISTA_(JGL)+JJ)
      ENDDO ! cycle over latitudes

!cdir nexpand(esplin)
      CALL ESPLIN(1,1,NDGUNG,NDGLG,1,NDGUXG,ISTART,IDLSM,IDGSA, &
       & IDGEN,1,ZWORKM,ZZERO,.FALSE.,.TRUE.)  

      DO JGL=1,NDGLG ! cycle over latitudes
        PFBUF(ISTA_(JGL)+JJ)=ZWORKM(JGL,1,1)
      ENDDO ! cycle over latitudes

    ENDDO

  ENDDO ! cycle over local wave number on this PE
!$OMP end parallel do

ENDIF

IF (LHOOK) CALL DR_HOOK('EBIPAUX',1,ZHOOK_HANDLE)
END SUBROUTINE EBIPAUX

