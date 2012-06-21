SUBROUTINE GPNORM1(PFLD,KDIM,KFIELDS,KSTGLO,KTYPE)

!**** *gpnorm1 * - Routine to calculate reproducible grid point norm

!     Purpose.
!     --------
! Routine to calculate reproducible grid point norm.

!**   Interface.
!     ----------
!        *CALL* *GPNORM1(PFLD,KDIM,KFIELDS,KSTGLO,KTYPE) *

!        Explicit arguments :
!        --------------------
!        PFLD     : if nproc is > 1 then PFLD is the distributed field
!        KDIM     : work dimension
!        KFIELDS  : number of levels
!        KSTGLO   : Offset identifying where actual work package starts
!        KTYPE    : =1 If field only contains points from real Globe
!                   =2 If field contains extension point and latitudes

!        Implicit arguments :
!        --------------------

!     Method.
!     -------
!        See documentation

!     Externals.
!     ----------

!     Reference.
!     ----------
!        ECMWF Research Department documentation of the IFS

!     Author.
!     -------
!        L. Isaksen *ECMWF*

!     Modifications.
!     --------------
!        Original : 96-07-07
!        Modified : 99-09-05 Inserted SET2PE. D.Salmond 
!        Modified : 00-09-01 by D.Dent : MPE to MPL conversion
!        Modified : 02-05-10 by S.Checker : changed MIMIMUM to MINIMUM
!        M.Hamrud      01-Oct-2003 CY28 Cleaning
!     ------------------------------------------------------------------

USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK

USE YOMMP    , ONLY :   MYPROC   ,NCOMBFLEN
USE YOMCT0   , ONLY : NPROC    ,NPRINTLEV,LALLOPR
USE YOMDIM   , ONLY : NDGLG
USE YOMLUN   , ONLY : NULOUT
USE YOMGEM   , ONLY : NLOENG   ,NSTAGP   ,NGPTOT   ,NGPTOTG
USE YOMGSTATS, ONLY : LSYNCSTATS

IMPLICIT NONE

INTEGER(KIND=JPIM),INTENT(IN)    :: KDIM 
INTEGER(KIND=JPIM),INTENT(IN)    :: KFIELDS 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PFLD(KDIM,KFIELDS) 
INTEGER(KIND=JPIM),INTENT(IN)    :: KSTGLO 
INTEGER(KIND=JPIM),INTENT(IN)    :: KTYPE 
REAL(KIND=JPRB),ALLOCATABLE :: ZSTOBUF(:,:),ZGPNAUX(:,:)

INTEGER(KIND=JPIM) ::  IGPNMASTER, INMAX, IOFF, IPTF, &
 & J, JF, JFLD, JGL,JL,IFF,ILF,IFLDS,IFLDMAX  

LOGICAL :: LLP

REAL(KIND=JPRB) :: ZAVE(KFIELDS), ZMAX(KFIELDS), ZMIN(KFIELDS)
REAL(KIND=JPRB) :: ZHOOK_HANDLE

#include "gathergpf.intfb.h"

IF (LHOOK) CALL DR_HOOK('GPNORM1',0,ZHOOK_HANDLE)
LLP = NPRINTLEV >= 1.OR. LALLOPR

IGPNMASTER=1

INMAX=KSTGLO+KDIM-1
!IF (INMAX < NGPTOT) RETURN
!     This call to gpnorm1 may only process KDIM=NPROMA subset of
!     the NGPTOT total number of grid points on this PE, so the
!     data has to be stored in a non-local array : ZGPNAUX.
IFLDMAX=MIN(KFIELDS,MAX(NCOMBFLEN/NGPTOTG/2,1))
ALLOCATE (ZGPNAUX(NGPTOTG,IFLDMAX))
IF(LLP)WRITE(NULOUT,9) 'ZGPNAUX   ',SIZE(ZGPNAUX),SHAPE(ZGPNAUX)
ALLOCATE (ZSTOBUF(NGPTOT,IFLDMAX))
IF(LLP)WRITE(NULOUT,9) 'ZSTOBUF  ',SIZE(ZSTOBUF),SHAPE(ZSTOBUF)
DO JFLD=1,KFIELDS,IFLDMAX
  IFF=JFLD
  ILF=MIN(IFF+IFLDMAX-1,KFIELDS)
  IFLDS=ILF-IFF+1
  IF (NPROC > 1) THEN
    CALL GSTATS(1926,0)
    DO JF=IFF,ILF
      DO JL=KSTGLO,MIN(INMAX,NGPTOT)
        ZSTOBUF(JL,JF-IFF+1)=PFLD(JL-KSTGLO+1,JF)
      ENDDO
    ENDDO
    CALL GSTATS(1926,1)
    CALL GATHERGPF(ZSTOBUF,ZGPNAUX,IFLDS,IGPNMASTER)
  ELSE
    CALL GSTATS(1926,0)
    IF (KTYPE == 2) THEN
      IOFF=0
      DO JGL=1,NDGLG
        IPTF=NSTAGP(JGL)+1
        DO JF=IFF,ILF
          DO JL=1,NLOENG(JGL)
            ZGPNAUX(IOFF+JL,JF-IFF+1)=PFLD(IPTF+JL,JF)
          ENDDO
        ENDDO
        IOFF=IOFF+NLOENG(JGL)
      ENDDO
    ELSE
      DO JF=IFF,ILF
        DO JL=KSTGLO,MIN(INMAX,NGPTOT)
          ZGPNAUX(JL,JF-IFF+1)=PFLD(JL-KSTGLO+1,JF)
        ENDDO
      ENDDO
    ENDIF
    CALL GSTATS(1926,1)
  ENDIF
! Now ZGPNAUX contains the core region for the whole Globe organised
! from N-S and E-W
  IF (MYPROC == IGPNMASTER.OR.NPROC == 1) THEN
    IF (.NOT.LSYNCSTATS) CALL GSTATS(1427,0)
!$OMP PARALLEL PRIVATE(JF,J)
!$OMP DO SCHEDULE(STATIC)
    DO JF=IFF,ILF
      ZAVE(JF)=ZGPNAUX(1,JF-IFF+1)
      ZMIN(JF)=ZGPNAUX(1,JF-IFF+1)
      ZMAX(JF)=ZGPNAUX(1,JF-IFF+1)
      DO J=2,NGPTOTG
        ZAVE(JF)=ZAVE(JF)+ZGPNAUX(J,JF-IFF+1)
        ZMIN(JF)=MIN(ZMIN(JF),ZGPNAUX(J,JF-IFF+1))
        ZMAX(JF)=MAX(ZMAX(JF),ZGPNAUX(J,JF-IFF+1))
      ENDDO
      ZAVE(JF)=ZAVE(JF)/NGPTOTG
    ENDDO
!$OMP END DO
!$OMP END PARALLEL
    IF (.NOT.LSYNCSTATS) CALL GSTATS(1427,1)
  ENDIF
ENDDO

!     All data has been received and norms calculated, so ZGPNAUX 
!     can be deallocated

DEALLOCATE (ZGPNAUX)
IF (LLP) WRITE(NULOUT,99) 'ZGPNAUX   '
DEALLOCATE(ZSTOBUF)
IF (LLP) WRITE(NULOUT,99) 'ZSTOBUF   '

IF (MYPROC == IGPNMASTER.OR.NPROC == 1) THEN
  WRITE(NULOUT,'(A)') '    GPNORM OUTPUT'
  WRITE(NULOUT,'(4(1X,A))') 'FIELD','    AVERAGE         ',&
   & '     MINIMUM        ','     MAXIMUM        '  
  DO JF=1,KFIELDS
    WRITE(NULOUT,'(1X,I5,3(1X,E21.15))') JF,ZAVE(JF),ZMIN(JF),ZMAX(JF)
  ENDDO
ENDIF

9 FORMAT(1X,'ARRAY ',A10,' ALLOCATED ',8I8)
99 FORMAT(1X,'ARRAY ',A10,' DEALLOCATED ')

IF (LHOOK) CALL DR_HOOK('GPNORM1',1,ZHOOK_HANDLE)
END SUBROUTINE GPNORM1
