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
USE YOMRIP  ,ONLY :NINDAT  ,NSSSSS
USE RANDOM_NUMBERS_MIX
!
!  ------------------------------------------------------------------
!
IMPLICIT NONE
INTEGER(KIND=JPIM),PARAMETER                    :: NMAX=100000,NVAR=5
INTEGER(KIND=JPIM), DIMENSION(:,:), ALLOCATABLE :: NUMFIC
REAL(KIND=JPRB),DIMENSION(:,:), ALLOCATABLE     :: ZMUL
INTEGER(KIND=JPIM),DIMENSION(NVAR)              :: NBLEV,NBLEVL,NLEVMAX
INTEGER(KIND=JPIM),INTENT(IN)                   :: NCOF
INTEGER(KIND=JPIM)                              :: NBVECT,NBPERT,NECH
INTEGER(KIND=JPIM)                              :: IDATEF(11), ILMO(12)
INTEGER(KIND=JPIM)                              :: JPER,JLEV,JVAR,JVEC
INTEGER(KIND=JPIM)                              :: IPER,IREP,IBAS,IPOS,ILENSP
REAL(KIND=JPRB)                                 :: ZPER(NMAX),ZBAS(NMAX)
REAL(KIND=JPRB)                                 :: REU,RHN,RTR,RHS,RLHN,RLTR,RLHS
REAL(KIND=JPRB)                                 :: RMULT
REAL(KIND=JPRB)                                 :: RCEU,RCHN,RCTR,RCHS
REAL(KIND=JPRB),DIMENSION(:,:,:,:), ALLOCATABLE :: ZOUT
CHARACTER (LEN=12),DIMENSION(NVAR)              :: CVAR=(/'PRESSION    '&
                                                        &,'FONC.COURANT'&
                                                        &,'POT.VITESSE '&
							&,'HUMI.SPECIFI'&
							&,'TEMPERATURE '/)
CHARACTER                                       :: CFI*16,CNOM*12,CNUM*3,CPREF*4,CNAME*20
CHARACTER (LEN=3)                               :: CVEC,CPER
CHARACTER (LEN=4)                               :: CECH
REAL(KIND=JPRB)                                 :: RCOEFVS,Z_RINC
REAL(KIND=JPRB),DIMENSION(:), ALLOCATABLE       :: HAZ
INTEGER(KIND=JPIM),PARAMETER                    :: ISHOUR=3600,ISDAY=86400
INTEGER(KIND=JPIM)                              :: GRAINE,ISSSS,NUSSSS,INC,NUDATE
TYPE(randomNumberStream)                        :: ESP
LOGICAL                                         :: LVERB
!
! ----------------------------
#include "abor1.intfb.h"
#include "setran.intfb.h"
! ----------------------------
NAMELIST/NAMENS/NBPERT,NBLEV,NBLEVL,NLEVMAX,NBVECT,LVERB
NAMELIST/NAMOPTI/NECH,RCEU,RCHN,RCTR,RCHS,RLHN,RLTR,RLHS
NAMELIST/NAMCOEFVS/RCOEFVS
!


PRINT*,"CONTROL",NCOF
IF(NCOF>1) THEN
  OPEN(4,FILE='N_namcombi')
ELSE
  OPEN(4,FILE='namcombi')
ENDIF
print*,"surv1"
REWIND (4)
READ(4,NAMENS)
READ(4,NAMOPTI)
print*,"surv2"
IF(NCOF>1) THEN
  REWIND (4)
  READ(4,NAMCOEFVS)
ENDIF
CLOSE (4)
print*,"surv3"
ALLOCATE(NUMFIC(2,0:NBVECT))
ALLOCATE(ZOUT(NVAR,NBLEV(3),NBPERT,NMAX))
ALLOCATE(HAZ(NBVECT*NBPERT))
ALLOCATE(ZMUL(NBVECT,NBPERT))
print*,"surv4"
ZPER(:)=0.0_JPRB
ZBAS(:)=0.0_JPRB
ZOUT(:,:,:,:)=0.0_JPRB
ZMUL(:,:)=0.0_JPRB
!!
print*,"COEFF",RCEU,RCHN,RCTR,RCHS
print*,RCOEFVS,NCOF
IF(NCOF>1) THEN
  REU=RCEU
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
  print*,REU
  print*,RHN
  print*,RTR
  print*,RHS
ELSE
 PRINT*,"1er APPEL, PAS DE COEFF"
 RHN=1.0_JPRB
 RTR=0.0_JPRB
 RHS=1.0_JPRB
ENDIF
PRINT*,"NBLEV",NBLEV
PRINT*,"NBVECT",NBVECT
PRINT*,"NBPERT",NBPERT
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
  NUMFIC(2,JPER)=10_JPIM+JPER
  CALL FAITOU(IREP,NUMFIC(2,JPER),.TRUE.,CNAME,'OLD',.TRUE.,&
 &              .TRUE.,0,1,1,'CADRE.OUT')
  CALL LFIMST(IREP,NUMFIC(2,JPER),.FALSE.)
  CALL FADIES(IREP,NUMFIC(2,JPER),IDATEF)
ENDDO

! Test pour gaussian sampling

ISSSS=IDATEF(7)*ISHOUR+IDATEF(4)*ISHOUR+IDATEF(5)*60

NUSSSS=MOD(ISSSS,ISDAY)

Z_RINC=REAL(ISSSS,JPRB)/REAL(ISDAY,JPRB)
INC=INT(Z_RINC)
IF (INC /= 0) THEN
  CALL UPDCAL(IDATEF(3),IDATEF(2),IDATEF(1),INC,&
& IDATEF(3),IDATEF(2),IDATEF(1),ILMO,20)
ENDIF
NUDATE=IDATEF(1)*10000+IDATEF(2)*100+IDATEF(3)


NINDAT=NUDATE
NSSSSS=ISSSS


GRAINE=0_JPIM
CALL SETRAN(GRAINE,ESP)
HAZ=0.0_JPRB
CALL gaussian_distribution(HAZ,ESP)

DO JPER=1,(NBVECT*NBPERT)
 IF(HAZ(JPER)>3.0) HAZ(JPER)=3.0_JPRB
 IF(HAZ(JPER)<-3.0) HAZ(JPER)=-3.0_JPRB
END DO

ZMUL=0.0_JPRB
DO JPER=1,NBPERT
  DO JVEC=1,NBVECT
    ZMUL(JVEC,JPER)=HAZ(JVEC+(NBVECT*(JPER-1)))
  END DO
END DO

PRINT*,"HAZ2"
DO JVEC=1,NBVECT
 PRINT*,ZMUL(JVEC,1),ZMUL(JVEC,5)
END DO
PRINT*,"--------------"



!
!             VERIFICATION MEMOIRE
!
CALL LFINFO(IREP,12,'SURFPRESSION',ILENSP,IPOS)
IF(ILENSP.GT.NMAX)THEN
  PRINT*,'ERREUR 1.4 : DIMENSION MEMOIRE INSUFFISANTE, ILEN=',ILENSP
  CALL ABOR1('ERREUR 1.4 : DIMENSION MEMOIRE INSUFFISANTE')
  STOP
ENDIF
!
!            2. CALCUL DE LA COMBINAISON
!
! ajout d'un coeff pour les VS EURAT pour limiter la sur-dipersion
! et d'un autre pour avoir plus de dispersion l'ete (mois 6,7,8,9)
RMULT=1.0_JPRB
DO JVEC=1, NBVECT
 IF(NCOF>1) THEN
   IF(JVEC<17) THEN
     RMULT=REU
   ENDIF
   IF((JVEC>16).AND.(JVEC<27)) THEN
     RMULT=RHN
   ENDIF
   IF((JVEC>26).AND.(JVEC<55)) THEN
     RMULT=RTR
   ENDIF
   IF((JVEC>54).AND.(JVEC<65)) THEN
     RMULT=RHS
   ENDIF
   PRINT*,"MOIS",IDATEF(2)
   IF((IDATEF(2)==6).OR.(IDATEF(2)==9)) THEN
     RMULT=RMULT*1.05
   ENDIF
   IF((IDATEF(2)==7).OR.(IDATEF(2)==8)) THEN
     RMULT=RMULT*1.1
   ENDIF
 ENDIF
 WRITE(CVEC,FMT='(I3.3)') JVEC
 CNAME='SVARPE'//TRIM(ADJUSTL(CVEC))//'+'//TRIM(ADJUSTL(CECH))
 print*,'cname=',cname
 NUMFIC(1,JVEC)=80_JPIM+JVEC
 CALL FAITOU(IREP,NUMFIC(1,JVEC),.TRUE.,CNAME,'OLD',.TRUE.,&
 &              .TRUE.,0,1,1,'CADRE.PERTURB')
 CALL LFIMST(IREP,NUMFIC(1,JVEC),.FALSE.)
 CALL FADIES(IREP,NUMFIC(1,JVEC),IDATEF) 
 
 DO JVAR=1,NVAR
  CNOM=CVAR(JVAR)
  DO JLEV=NLEVMAX(JVAR),NBLEV(JVAR)
    IF (JVAR==1) THEN
      CPREF='SURF'
    ELSE
      WRITE(CNUM,'(I3.3)') JLEV
      CPREF='S'//CNUM
    ENDIF
    CFI=CPREF//TRIM(ADJUSTL(CNOM))
    IF(JVEC==1) THEN
     CALL LFINFO(IREP,11,CFI,IBAS,IPOS)
     CALL FACILE(IREP,11,CPREF,JLEV,CNOM,ZBAS   ,.TRUE.)
     DO JPER=1,NBPERT
        ZOUT(JVAR,JLEV,JPER,:)=ZBAS(:)
     ENDDO
    ENDIF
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
DEALLOCATE(HAZ)
DEALLOCATE(ZMUL)
!
PRINT*,'FIN'
!
END
