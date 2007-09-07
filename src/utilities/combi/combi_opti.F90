      SUBROUTINE COMBI_OPTI(PCOEFF)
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

INTEGER(KIND=JPIM),PARAMETER                  :: NMAX=100000,NVAR=5
INTEGER(KIND=JPIM),DIMENSION(:,:),ALLOCATABLE :: NUMFIC(:,:)
INTEGER(KIND=JPIM),DIMENSION(NVAR)            :: NBLEV,NBLEVL
INTEGER(KIND=JPIM)                            :: NBVECT,NBPERT,NECH
INTEGER(KIND=JPIM)                            :: IDATEF(11)
!Ajout
INTEGER(KIND=JPIM)                            :: JPER,JLEV,JVAR,JVEC
INTEGER(KIND=JPIM)                            :: IPER,IREP,IBAS,IPOS,ILENSP
!Ajout
REAL(KIND=JPRB)                               :: ZPER(NMAX),ZBAS(NMAX)
REAL(KIND=JPRB),DIMENSION(:,:), ALLOCATABLE   :: ZOUT(:,:)
REAL(KIND=JPRB)                               :: ZMUL(32,8)
REAL(KIND=JPRB),INTENT(IN)                    :: PCOEFF
CHARACTER (LEN=12),DIMENSION(NVAR)            :: CVAR=(/'PRESSION    '&
                                                      &,'FONC.COURANT'&
                                                      &,'POT.VITESSE '&
                                                      &,'HUMI.SPECIFI'&
                                                      &,'TEMPERATURE '/)
CHARACTER                                     :: CFI*16,CNOM*12,CNUM*3,CPREF*4,CNAME*20
CHARACTER (LEN=3)                             :: CVEC,CPER
CHARACTER (LEN=4)                             :: CECH

! CHARACTER (LEN=6) :: CP
! ----------------------------
#include "abor1.intfb.h"
! ----------------------------
NAMELIST/NAMENS/NBPERT,NBVECT,NBLEV,NBLEVL
NAMELIST/NAMOPTI/ZMUL,NECH
!
ZMUL=0.0_JPRB
!
OPEN(4,FILE='namcombi')
REWIND (4)
READ(4,NAMENS)
READ(4,NAMOPTI)
CLOSE (4)
ALLOCATE(NUMFIC(2,0:NBVECT))
ALLOCATE(ZOUT(NBPERT,NMAX))
ZPER(:)=0.0_JPRB
ZBAS(:)=0.0_JPRB
ZOUT(:,:)=0.0_JPRB
ZMUL=PCOEFF*ZMUL
!
!
!     1.    OPEN FA FILES
!
WRITE(CECH,FMT='(I4.4)') NECH
!
DO JPER=0, NBPERT
  WRITE(CPER,FMT='(I3.3)') JPER
  CNAME='ICLR_'//TRIM(ADJUSTL(CPER))
  print*,'cname=',cname
  NUMFIC(2,JPER)=30_JPIM+JPER
  CALL FAITOU(IREP,NUMFIC(2,JPER),.TRUE.,CNAME,'OLD',.TRUE.,&
 &              .TRUE.,2,1,1,'CADRE.OUT')
  CALL LFIMST(IREP,NUMFIC(2,JPER),.FALSE.)
  CALL FADIES(IREP,NUMFIC(2,JPER),IDATEF)
ENDDO
!
!             VERIFICATION MEMOIRE
!
CALL LFINFO(IREP,30,'SURFPRESSION',ILENSP,IPOS)
IF(ILENSP.GT.NMAX)THEN
  PRINT*,'ERREUR 1.4 : DIMENSION MEMOIRE INSUFFISANTE, ILEN=',ILENSP
  CALL ABOR1('ERREUR 1.4 : DIMENSION MEMOIRE INSUFFISANTE')
  STOP
ENDIF
!
!            2. CALCUL DE LA COMBINAISON
!
DO JVAR=1,NVAR
  PRINT*,'JVAR=',JVAR
  CNOM=CVAR(JVAR)
  PRINT*,CNOM
  DO JLEV=1,NBLEVL(JVAR)
    PRINT*,'JLEV=',JLEV
    IF (JVAR==1) THEN
      CPREF='SURF'
    ELSE
      WRITE(CNUM,'(I3.3)') JLEV
      CPREF='S'//CNUM
    ENDIF
    CFI=CPREF//TRIM(ADJUSTL(CNOM))
    CALL LFINFO(IREP,30,CFI,IBAS,IPOS)
    CALL FACILE(IREP,30,CPREF,JLEV,CNOM,ZBAS   ,.TRUE.)
    DO JPER=1,NBPERT
      ZOUT(JPER,:)=ZBAS(:)
    ENDDO
    DO JVEC=1, NBVECT
      WRITE(CVEC,FMT='(I3.3)') JVEC
      CNAME='SVARPE'//TRIM(ADJUSTL(CVEC))//'+'//TRIM(ADJUSTL(CECH))
      print*,cname
      NUMFIC(1,JVEC)=60_JPIM+JVEC
      CALL FAITOU(IREP,NUMFIC(1,JVEC),.TRUE.,CNAME,'OLD',.TRUE.,&
     &              .TRUE.,2,1,1,'CADRE.PERTURB')
      CALL LFIMST(IREP,NUMFIC(1,JVEC),.FALSE.)
      CALL FADIES(IREP,NUMFIC(1,JVEC),IDATEF)
      PRINT*,'JVEC=',JVEC
      CALL LFINFO(IREP,NUMFIC(1,JVEC),CFI,IPER,IPOS)
      CALL FACILE(IREP,NUMFIC(1,JVEC),CPREF,JLEV,CNOM,ZPER   ,.TRUE.)
      CALL FAIRME(IREP,NUMFIC(1,JVEC),'UNKNOWN')
      CLOSE(NUMFIC(1,JVEC))
      IF (IPER.NE.IBAS) THEN
        PRINT*,'ERREUR 2.1.1 : FICHIER INCOHERENT'
        PRINT*,'PERTURB : ',IPER,'  BASE : ',IBAS
        CALL ABOR1('FICHIERS INCOHERENTS')
        STOP
      ENDIF
      DO JPER=1,NBPERT
        PRINT*,'JPER=',JPER,'  ZMUL=',ZMUL(JVEC,JPER)
        ZOUT(JPER,:)=ZOUT(JPER,:)+ZPER(:)*ZMUL(JVEC,JPER)
      ENDDO
    ENDDO
    DO JPER=1,NBPERT
      CALL FAIENC(IREP,NUMFIC(2,JPER),CPREF,JLEV,CNOM,ZOUT(JPER,:),.TRUE.)
    ENDDO
    ZOUT=0.0_JPRB
    ZPER=0.0_JPRB
    ZBAS=0.0_JPRB
  ENDDO
ENDDO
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
