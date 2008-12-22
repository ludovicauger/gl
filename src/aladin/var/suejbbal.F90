SUBROUTINE SUEJBBAL(CDJBTYPE,KPRT)

USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK

USE YOMDIM   ,ONLY : NFLEVG   ,NSMAX  ,NMSMAX ,NUMP   ,NSPEC2G
USE YOMCT0   ,ONLY : NPROC
USE YOMJG    ,ONLY : STPS     ,SDIV     ,SHUM     ,BFACT    ,&
                     & LJBBALBETA, NSMAX_JB, NMSMAX_JB
USE YOMLUN   ,ONLY : NULOUT   ,NULTMP
USE YOMLAP   ,ONLY : MYMS
USE YOMMP    ,ONLY : MYPROC
USE YEMLAP   ,ONLY : NESM0    ,NESM0G   ,NCPL4M

#ifdef DOC
!**** *SUEJBBAL* - Prepare balance specifications for background constraint Jb

!     Purpose. Prepare the error covariance model.
!     --------

!     Interface. CALL SUEJBBAL
!     ----------

!     Explicit arguments : In : CDJBTYPE = config string for Jb
!     -------------------- In : KPRT = print level

!     Implicit arguments : common YOMJG and related files.
!     --------------------

!     Method.
!     -------

!     Externals: see below.
!     ----------

!     Author : Andras Horanyi *CNRM/GMAP/EXT*
!     --------

!     Modifications :
!     ---------------
!     97-11-21 ORIGINAL
!     98-04-20 Modified : M. Siroka - new Jb - reading bal files (beta,q)
!     98-06-24 Modified : M. Siroka - checking domain params. (EDOG routine)
!     99-06-10 C. Fischer - update for al11t2
!     99-06-16 M. Siroka - clean 'NONSEP93'
!     02-03-26 M. Jerczynski : removal of LGSA
!        M.Hamrud      01-Oct-2003 CY28 Cleaning
!        R.El Ouaraini 18-Feb-2004 Beta-plane balance for Aladin
!        C.Soci        07-Oct-2004 CY29 cleaning 
!     ------------------------------------------------------------------
#endif

IMPLICIT NONE

!        Temporary data arrays
CHARACTER(LEN=10) ,INTENT(IN)    :: CDJBTYPE 
INTEGER(KIND=JPIM)               :: KPRT ! Argument NOT used
REAL(KIND=JPRB),ALLOCATABLE :: ZSTPS(:,:,:),ZSDIV(:,:,:),ZSHUM(:,:,:)
REAL(KIND=JPRB),ALLOCATABLE :: ZBFACT(:)
!        GSA file-specific data
CHARACTER :: CLID*10,CLCOM*70

!        Arguments
INTEGER(KIND=JPIM) :: ICHKWD, IDATE, IDIM1, IDIM2, IFLEV, ILENDEF, &
 & INBMAT, INBSET, IORIG, IPAR1, IPAR2, ISETDIST, &
 & ISPEC2, ITIME, ITRUNC, ITYPDI1, ITYPDI2, &
 & ITYPMAT, IWEIGHT, JJ, JK, JN, IDGL, IDGUX, &
 & IDLON, IDLUX, IFLEVG, IMSMAX, IISMAX, &
 & IOMASTER, INMLOC, INMG, JMLOC, IM  

REAL(KIND=JPRB) :: ZLAT0, ZLAT1, ZLAT2, ZLON0, ZLON1, ZLON2
REAL(KIND=JPRB) :: ZHOOK_HANDLE

#include "abor1.intfb.h"
#include "ecommjbbal.intfb.h"
#include "suejbbalbeta.intfb.h"
#include "edog.intfb.h"

!     -----------------------------------------------------------------

!        0. Preliminary printouts

IF (LHOOK) CALL DR_HOOK('SUEJBBAL',0,ZHOOK_HANDLE)
WRITE(NULOUT,*) 'SUEJBBAL: Jb balance, config=',CDJBTYPE
IF(CDJBTYPE=='STABAL96') THEN
  WRITE(NULOUT,*) ' Statistical linear balance (BALSTAT)'
ELSE
  CALL ABOR1('Unknown Jb balance config')
ENDIF
!-----------------------------------------------------------------------

!  1. Setup of the statistical balance operator (J.Derber, L.Berre)

IOMASTER = 1
WRITE(NULOUT,*) 'Read data for statistical balance operator'

!   1.1 Allocate input arrays

ITRUNC=NSMAX
IFLEV=NFLEVG
WRITE(NULOUT,*) '   assumed file geometry : ',&
 & ' nsmax=',itrunc,' nflev=',iflev  
ISPEC2=NSPEC2G
ALLOCATE(ZSDIV(IFLEV,IFLEV,0:ITRUNC),&
 & ZSTPS(IFLEV+1,2*IFLEV,0:ITRUNC),&
 & ZSHUM(IFLEV,3*IFLEV+1,0:ITRUNC),ZBFACT(ISPEC2)  )  

WRITE(NULOUT,9990) 'ZSTPS   ',SIZE(ZSTPS),SHAPE(ZSTPS)
WRITE(NULOUT,9990) 'ZSDIV   ',SIZE(ZSDIV),SHAPE(ZSDIV)
WRITE(NULOUT,9990) 'ZSHUM   ',SIZE(ZSHUM),SHAPE(ZSHUM)
WRITE(NULOUT,9990) 'ZBFACT  ',SIZE(ZBFACT),SHAPE(ZBFACT)
9990 FORMAT(1X,'ARRAY ',A10,' ALLOCATED ',8I8)

!    1.2.1 Read STABAL file, binary style

IF (MYPROC==IOMASTER) THEN
  CALL GSTATS(1706,0)

!    1.2.2 Read STABAL file, GSA style

!  GSA file header

  OPEN(NULTMP,FILE='stabal96.bal',FORM='unformatted')
  READ(NULTMP) CLID
  WRITE(NULOUT,*) 'GSA ID=',CLID
  IF(CLID/='ALADIN98') CALL ABOR1('Bad ID in GSA file')
!   control word 'ALADIN98' introduced by M.Monteiro (check your festat prog.)

  READ(NULTMP) CLCOM
  WRITE(NULOUT,*) ' Description : ',CLCOM
  READ(NULTMP) IORIG,IDATE,ITIME,INBSET
  WRITE(NULOUT,*) ' Center=',IORIG,' Date=',IDATE,ITIME

!  GSA set 0 header : model geometry definition (LAM case !)

  READ(NULTMP) INBMAT,IWEIGHT,ITYPMAT,ISETDIST,ILENDEF
  READ(NULTMP) IDIM1,IDIM2,IPAR1,IPAR2,ITYPDI1,ITYPDI2

  IF (ITYPMAT/=0) CALL ABOR1('No model geometry description')
  IF ((IDIM1/=1).OR.(IDIM2/=13).OR.(IPAR1/=50).OR.(IPAR2/=0)&
   & .OR.(ITYPDI1/=0).OR.(ITYPDI2/=0)) CALL ABOR1 &
   & ('Nonexpected parameters for model geometry description')  

  READ(NULTMP)
  READ(NULTMP)

  READ(NULTMP) ZLON1,ZLAT1,ZLON2,ZLAT2,ZLON0,ZLAT0,&
   & IDGL,IDLON,IDGUX,IDLUX,IISMAX,IMSMAX,IFLEVG,ICHKWD  
  IF(ICHKWD /= 3141592) CALL ABOR1('Bad GSA control word')

!  check model geometry description
!  (LELAM case, adapted for some files only, check your festat prog. !)

  CALL EDOG(ZLON0,ZLAT0,ZLON1,ZLAT1,ZLON2,ZLAT2,&
   & IDGL,IDLON,IDGUX,IDLUX,IISMAX,IMSMAX,IFLEVG)  

!  GSA set 1 : header and (fact) coefficients

  WRITE(NULOUT,*) ' reading GSA set 1'
  READ(NULTMP) INBMAT,IWEIGHT,ITYPMAT,ISETDIST,ILENDEF
  READ(NULTMP) IDIM1,IDIM2,IPAR1,IPAR2,ITYPDI1,ITYPDI2
  READ(NULTMP)
  READ(NULTMP)
  IF(ITYPMAT/=4) CALL ABOR1('Not horiz balance in GSA set 1')
  IF(IDIM2/=ISPEC2) CALL ABOR1('Bad resolution in GSA set 1')
  READ(NULTMP)
  READ(NULTMP) (ZBFACT(JJ),JJ=1,ISPEC2),ICHKWD
  IF(ICHKWD /= 3141592) CALL ABOR1('Bad GSA control word')

!  GSA set 2 : SDIV matrices

  WRITE(NULOUT,*) ' reading GSA set 2'
  READ(NULTMP) INBMAT,IWEIGHT,ITYPMAT,ISETDIST,ILENDEF
  READ(NULTMP) IDIM1,IDIM2,IPAR1,IPAR2,ITYPDI1,ITYPDI2
  READ(NULTMP)
  READ(NULTMP)
  IF(ITYPMAT/=5) CALL ABOR1('Not vert balance in GSA set 2')
  IF((IDIM1/=IFLEV).OR.(IDIM2/=IFLEV))&
   & CALL ABOR1('Bad vertical resolution in GSA set 2')  
  IF((IPAR1/=11).OR.(IPAR2/=15))&
   & CALL ABOR1('Not Pb->divb operator in GSA set 2')  
  DO JN=0,ITRUNC
    READ(NULTMP)
    READ(NULTMP) ((ZSDIV(JJ,JK,JN),JK=1,IFLEV),JJ=1,IFLEV),ICHKWD
    IF(ICHKWD /= 3141592) CALL ABOR1('Bad GSA control word')
  ENDDO

!  GSA set 3 : STPS/Pb matrices

  WRITE(NULOUT,*) ' reading GSA set 3'
  READ(NULTMP) INBMAT,IWEIGHT,ITYPMAT,ISETDIST,ILENDEF
  READ(NULTMP) IDIM1,IDIM2,IPAR1,IPAR2,ITYPDI1,ITYPDI2
  READ(NULTMP)
  READ(NULTMP)
  IF((IPAR1/=13).OR.(IPAR2/=15))&
   & CALL ABOR1('Not Pb->Tpsb operator in GSA set 3')  
  DO JN=0,ITRUNC
    READ(NULTMP)
    READ(NULTMP) ((ZSTPS(JJ,JK,JN),JK=1,IFLEV),JJ=1,IFLEV+1),ICHKWD
    IF(ICHKWD /= 3141592) CALL ABOR1('Bad GSA control word')
  ENDDO

!  GSA set 4 : STPS/divu matrices

  WRITE(NULOUT,*) ' reading GSA set 4'
  READ(NULTMP) INBMAT,IWEIGHT,ITYPMAT,ISETDIST,ILENDEF
  READ(NULTMP) IDIM1,IDIM2,IPAR1,IPAR2,ITYPDI1,ITYPDI2
  READ(NULTMP)
  READ(NULTMP)
  IF((IPAR1/=13).OR.(IPAR2/=12))&
   & CALL ABOR1('Not divu->Tpsb operator in GSA set 4')  
  DO JN=0,ITRUNC
    READ(NULTMP)
    READ(NULTMP) ((ZSTPS(JJ,IFLEV+JK,JN),JK=1,IFLEV),JJ=1,IFLEV+1),ICHKWD
    IF(ICHKWD /= 3141592) CALL ABOR1('Bad GSA control word')
  ENDDO

!  GSA set 5 : SHUM/Pb matrices

  WRITE(NULOUT,*) ' reading GSA set 5 '
  READ(NULTMP) INBMAT,IWEIGHT,ITYPMAT,ISETDIST,ILENDEF
  READ(NULTMP) IDIM1,IDIM2,IPAR1,IPAR2,ITYPDI1,ITYPDI2
  READ(NULTMP)
  READ(NULTMP)
  IF((IPAR1/=16).OR.(IPAR2/=15))&
   & CALL ABOR1('Not Pb->qb operator in GSA set 5')  
  DO JN=0,ITRUNC
    READ(NULTMP)
    READ(NULTMP) ((ZSHUM(JJ,JK,JN),JK=1,IFLEV),JJ=1,IFLEV),ICHKWD
    IF(ICHKWD /= 3141592) CALL ABOR1('Bad GSA control word')
  ENDDO

!  GSA set 6 : SHUM/divu matrices

  WRITE(NULOUT,*) ' reading GSA set 6 '
  READ(NULTMP) INBMAT,IWEIGHT,ITYPMAT,ISETDIST,ILENDEF
  READ(NULTMP) IDIM1,IDIM2,IPAR1,IPAR2,ITYPDI1,ITYPDI2
  READ(NULTMP)
  READ(NULTMP)
  IF((IPAR1/=16).OR.(IPAR2/=12))&
   & CALL ABOR1('Not divu->qb operator in GSA set 6')  
  DO JN=0,ITRUNC
    READ(NULTMP)
    READ(NULTMP) ((ZSHUM(JJ,JK+IFLEV,JN),JK=1,IFLEV),JJ=1,IFLEV),ICHKWD
    IF(ICHKWD /= 3141592) CALL ABOR1('Bad GSA control word')
  ENDDO

!  GSA set 7 : SHUM/Tpsu matrices

  WRITE(NULOUT,*) ' reading GSA set 7 '
  READ(NULTMP) INBMAT,IWEIGHT,ITYPMAT,ISETDIST,ILENDEF
  READ(NULTMP) IDIM1,IDIM2,IPAR1,IPAR2,ITYPDI1,ITYPDI2
  READ(NULTMP)
  READ(NULTMP)
  IF((IPAR1/=16).OR.(IPAR2/=14))&
   & CALL ABOR1('Not Tpsu->qb operator in GSA set 7')  
  DO JN=0,ITRUNC
    READ(NULTMP)
    READ(NULTMP) ((ZSHUM(JJ,JK+2*IFLEV,JN)&
     & ,JK=1,IFLEV+1),JJ=1,IFLEV),ICHKWD  
    IF(ICHKWD /= 3141592) CALL ABOR1('Bad GSA control word')
  ENDDO
  CLOSE(NULTMP)
  CALL GSTATS(1706,1)
ENDIF

!  2.1 Distribute to other processors

IF (NPROC>1) THEN
  CALL ECOMMJBBAL(IFLEV,ITRUNC,ISPEC2,ZBFACT,ZSDIV,ZSTPS,ZSHUM)
ENDIF

!  2.2 Convert into model geometry

IF (IFLEV/=NFLEVG)CALL ABOR1(' Vertical balance interpol not implemented')
IF (NSMAX>ITRUNC) CALL ABOR1(' Stat balance is only up to NSMAX')
IF (NSMAX<ITRUNC) WRITE(NULOUT,*) 'Truncating balance'
SDIV(:,:,:)=ZSDIV(:,:,0:NSMAX)
STPS(:,:,:)=ZSTPS(:,:,0:NSMAX)
SHUM(:,:,:)=ZSHUM(:,:,0:NSMAX)

!  distribute zbfact among procs in state vector-type
!  because bfact is of size nspec2

DO JMLOC = 1, NUMP
  IM=MYMS(JMLOC)
  DO JN = 0, NCPL4M(IM)-1
    INMLOC = NESM0(IM)+JN
    INMG = NESM0G(IM)+JN
    BFACT(INMLOC) = ZBFACT(INMG)
  ENDDO
ENDDO

IF (LJBBALBETA) THEN
  CALL SUEJBBALBETA
ENDIF

IF (ALLOCATED(ZSTPS)) DEALLOCATE(ZSTPS)
IF (ALLOCATED(ZSDIV)) DEALLOCATE(ZSDIV)
IF (ALLOCATED(ZSHUM)) DEALLOCATE(ZSHUM)
IF (ALLOCATED(ZBFACT)) DEALLOCATE(ZBFACT)

IF (LHOOK) CALL DR_HOOK('SUEJBBAL',1,ZHOOK_HANDLE)
END SUBROUTINE SUEJBBAL
