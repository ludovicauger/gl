      SUBROUTINE COMBI_OPTI(NCOF)
!
!**** *COMBI_OPTI*   COMBI tool
!
!     Purpose.
!     --------
!          This subroutine combines the singular vectors
!          according the coefficient PCOEF in the PEACE framework.
!
!**   Interface.
!     ----------
!        *CALL* *COMBI_OPTI(..)

!        Explicit arguments :
!        --------------------
!        INPUT:
!          PCOEFF : coefficient to be used in the SVs combination.

!     Method.
!     -------
!        See documentation

!     Externals.
!     ----------
!        None

!     Reference.
!     ----------
!        PEACE documentation.
!
!     Author.
!     -------
!        J. NICOLAU (METEO FRANCE/DPREVI/COMPAS/P)

!     Modifications.
!     --------------
!        Original : DECEMBER 2004.
!        Janvier 2007 : C. Labadie - redefinition des types selon ARPEGE
!                                    passage en implicit none
!                                    rajout de l'appel a ABOR1
!  ------------------------------------------------------------------
!
USE PARKIND1  ,ONLY : JPIM     ,JPRB
!
!  ------------------------------------------------------------------
!
IMPLICIT NONE
INTEGER(KIND=JPIM),PARAMETER                    :: NMAX=100000,NVAR=5
INTEGER(KIND=JPIM), DIMENSION(:,:), ALLOCATABLE :: NUMFIC
INTEGER(KIND=JPIM),DIMENSION(NVAR)              :: NBLEV,NBLEVL
INTEGER(KIND=JPIM),INTENT(IN)                   :: NCOF
INTEGER(KIND=JPIM)                              :: NBVECT,NBPERT,NECH
INTEGER(KIND=JPIM)                              :: IDATEF(11)
INTEGER(KIND=JPIM)                              :: JPER,JLEV,JVAR,JVEC
INTEGER(KIND=JPIM)                              :: IPER,IREP,IBAS,IPOS,ILENSP
REAL(KIND=JPRB)                                 :: ZPER(NMAX),ZBAS(NMAX)
REAL(KIND=JPRB)                                 :: RHN,RTR,RHS,RLHN,RLTR,RLHS
REAL(KIND=JPRB)                                 :: RMULT
REAL(KIND=JPRB)                                 :: RCHN,RCTR,RCHS
REAL(KIND=JPRB),DIMENSION(:,:,:,:), ALLOCATABLE :: ZOUT
REAL(KIND=JPRB)                                 :: ZMUL(56,5)
CHARACTER (LEN=12),DIMENSION(NVAR)              :: CVAR=(/'PRESSION    '&
                                                        &,'FONC.COURANT'&
                                                        &,'POT.VITESSE '&
							&,'HUMI.SPECIFI'&
							&,'TEMPERATURE '/)
CHARACTER                                       :: CFI*16,CNOM*12,CNUM*3,CPREF*4,CNAME*20
CHARACTER (LEN=3)                               :: CVEC,CPER
CHARACTER (LEN=4)                               :: CECH
REAL(KIND=JPRB)                                 :: RCOEFVS
!
! ----------------------------
#include "abor1.intfb.h"
! ----------------------------
NAMELIST/NAMENS/NBPERT,NBVECT,NBLEV,NBLEVL
NAMELIST/NAMOPTI/ZMUL,NECH,RCHN,RCTR,RCHS,RLHN,RLTR,RLHS
NAMELIST/NAMCOEFVS/RCOEFVS
!
ZMUL=0.0_JPRB
!
PRINT*,"CONTROL",NCOF
IF(NCOF>1) THEN
  OPEN(4,FILE='N_namcombi')
ELSE
  OPEN(4,FILE='namcombi')
ENDIF
REWIND (4)
READ(4,NAMENS)
READ(4,NAMOPTI)
IF(NCOF>1) THEN
  REWIND (4)
  READ(4,NAMCOEFVS)
ENDIF
CLOSE (4)
ALLOCATE(NUMFIC(2,0:NBVECT))
ALLOCATE(ZOUT(NVAR,NBLEV(3),NBPERT,NMAX))
ZPER(:)=0.0_JPRB
ZBAS(:)=0.0_JPRB
ZOUT(:,:,:,:)=0.0_JPRB
!!
IF(NCOF>1) THEN
  RHN=(RCHN*RCOEFVS)
  RTR=(RCTR*RCOEFVS)
  RHS=(RCHS*RCOEFVS)
  
  IF(RHN>RLHN) THEN
    RHN=(RLHN/RCOEFVS)
  ELSE
    RHN=RCHN
  ENDIF
  
  IF(RTR>RLTR) THEN
    RTR=(RLTR/RCOEFVS)
  ELSE
    RTR=RCTR
  ENDIF
  
  IF(RHS>RLHS) THEN
    RHS=(RLHS/RCOEFVS)
  ELSE
    RHS=RCHS
  ENDIF
  PRINT*,"les coeffs finaux"
  print*,RHN
  print*,RTR
  print*,RHS
ELSE
 PRINT*,"1er APPEL, PAS DE COEFF"
 RHN=1.0_JPRB
 RTR=1.0_JPRB
 RHS=1.0_JPRB
ENDIF

PRINT*,"NBLEV",NBLEV
PRINT*,"NBVECT",NBVECT
PRINT*,"CHANGEMENTS"
PRINT*,"----------------------------------------"
PRINT*,"----------------------------------------"

!
!     1.    OPEN FA FILES
!
WRITE(CECH,FMT='(I4.4)') NECH
!
DO JPER=0, NBPERT
  WRITE(CPER,FMT='(I3.3)') JPER
  CNAME='ICLR_'//TRIM(ADJUSTL(CPER))
  print*,'cname=',cname
  NUMFIC(2,JPER)=15_JPIM+JPER
  CALL FAITOU(IREP,NUMFIC(2,JPER),.TRUE.,CNAME,'OLD',.TRUE.,&
 &              .TRUE.,2,1,1,'CADRE.OUT')
  CALL LFIMST(IREP,NUMFIC(2,JPER),.FALSE.)
  CALL FADIES(IREP,NUMFIC(2,JPER),IDATEF)
ENDDO


!
!             VERIFICATION MEMOIRE
!
CALL LFINFO(IREP,15,'SURFPRESSION',ILENSP,IPOS)
IF(ILENSP.GT.NMAX)THEN
  PRINT*,'ERREUR 1.4 : DIMENSION MEMOIRE INSUFFISANTE, ILEN=',ILENSP
  CALL ABOR1('ERREUR 1.4 : DIMENSION MEMOIRE INSUFFISANTE')
  STOP
ENDIF
!
!            2. CALCUL DE LA COMBINAISON
!
RMULT=1.0_JPRB
DO JVEC=1, NBVECT
 IF(NCOF>1) THEN
   IF((JVEC>16).AND.(JVEC<27)) THEN
     RMULT=RHN
   ENDIF
   IF((JVEC>26).AND.(JVEC<37)) THEN
     RMULT=RTR
   ENDIF
   IF((JVEC>36).AND.(JVEC<57)) THEN
     RMULT=RHS
   ENDIF
 ENDIF
 PRINT*,"JVEC",JVEC,RMULT
 WRITE(CVEC,FMT='(I3.3)') JVEC
 CNAME='SVARPE'//TRIM(ADJUSTL(CVEC))//'+'//TRIM(ADJUSTL(CECH))
 print*,'cname=',cname
 NUMFIC(1,JVEC)=20_JPIM+JVEC
 CALL FAITOU(IREP,NUMFIC(1,JVEC),.TRUE.,CNAME,'OLD',.TRUE.,&
 &              .TRUE.,2,1,1,'CADRE.PERTURB')
 CALL LFIMST(IREP,NUMFIC(1,JVEC),.FALSE.)
 CALL FADIES(IREP,NUMFIC(1,JVEC),IDATEF) 
 
 DO JVAR=1,NVAR
  PRINT*,'JVAR=',JVAR
  CNOM=CVAR(JVAR)
  PRINT*,CNOM
  DO JLEV=1,NBLEV(JVAR)
    PRINT*,'JLEV=',JLEV
    IF (JVAR==1) THEN
      CPREF='SURF'
    ELSE
      WRITE(CNUM,'(I3.3)') JLEV
      CPREF='S'//CNUM
    ENDIF
    CFI=CPREF//TRIM(ADJUSTL(CNOM))
    IF(JVEC==1) THEN
     CALL LFINFO(IREP,15,CFI,IBAS,IPOS)
     CALL FACILE(IREP,15,CPREF,JLEV,CNOM,ZBAS   ,.TRUE.)
     DO JPER=1,NBPERT
        ZOUT(JVAR,JLEV,JPER,:)=ZBAS(:)
     ENDDO
    ENDIF
    PRINT*,'JVEC=',JVEC
    CALL LFINFO(IREP,NUMFIC(1,JVEC),CFI,IPER,IPOS)
    CALL FACILE(IREP,NUMFIC(1,JVEC),CPREF,JLEV,CNOM,ZPER   ,.TRUE.)

    DO JPER=1,NBPERT
       ZOUT(JVAR,JLEV,JPER,:)=ZOUT(JVAR,JLEV,JPER,:)+ZPER(:)*(RMULT*ZMUL(JVEC,JPER))
    ENDDO
    ZPER=0.0_JPRB
    ZBAS=0.0_JPRB
    IF(JVEC==NBVECT) THEN
      DO JPER=1,NBPERT
        CALL FAIENC(IREP,NUMFIC(2,JPER),CPREF,JLEV,CNOM,ZOUT(JVAR,JLEV,JPER,:),.TRUE.)
      ENDDO
    ENDIF
   END DO
  END DO
  CALL FAIRME(IREP,NUMFIC(1,JVEC),'UNKNOWN')
  CLOSE(NUMFIC(1,JVEC))
END DO
 
!
!        3. FERMETURE DES FICHIERS
!
DO JPER=1, NBPERT
  CALL FAIRME(IREP,NUMFIC(2,JPER),'UNKNOWN')
  CLOSE(NUMFIC(2,JPER))
ENDDO


!
PRINT*,'DEALLOC'
!
DEALLOCATE(NUMFIC)
DEALLOCATE(ZOUT)
!
PRINT*,'FIN'
!
END
