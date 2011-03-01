SUBROUTINE EINCLIB

!**** *EINCLIB*

!     PURPOSE.
!     --------

!      Horizontal and vertical interpolation of the fields used in the
!      linear photochemical parameterization of ozone; biperiodization

!**   INTERFACE.
!     ----------

!     CALL EINCLIB

!     METHOD.
!     -------

!      The fields are read on units 11,12,...,22 (one unit per month).
!      They are interpolated on the gaussian grid.
!      Then they are interpolated linearly in pressure
!      Finally they are written on Arpege file units 41,42,...,52

!     EXTERNALS.
!     ----------

!     EGEO923
!     EINTER8
!     INTRV2
!     EBICLI
!     CCHIEN
!     ABOR1
!     FA-LFI package (FAITOU,FAIENC,LFILAF,FAIRME)

!     AUTHORS.
!     --------

!         Z.Bencetic Klaic, SEP 98
!                from INCLIB (M. Deque, JAN 91)
!                and EINCLI1 (L. Gerard, MAY 97)

!     MODIFICATIONS.
!     --------------
!         D. Giard 98-12-08 YOMCLI instead of PARAMETER, new biper.
!         D. Giard 00-09-12 storing as spectral fields suppressed
!    R. El Khatib : 01-12-06 Cleaning sm variables
!         D. Giard 01-11-30 message passing : global variables
!        M.Hamrud      01-Oct-2003 CY28 Cleaning
!        R.ZAABOUL     08-Dec-2003 New arguments for EBICLI
!         D. Giard 05-04-07 new call to EBICLI
!     ------------------------------------------------------------------

USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK

USE YOMCLI   , ONLY : NPINT    ,NDATX    ,NDATY
USE YOMDIM   , ONLY : NDGLG     ,NDGUNG    ,NDGUXG    ,NDLUNG    ,&
 & NDLUXG    ,NDLON    ,NFLEVG  ,LNOEXTZ
USE YOMGEM   , ONLY : NGPTOTG
USE YOMLUN   , ONLY : NULOUT
USE YOMSTA   , ONLY : STPRE
USE YOMCST   , ONLY : RNAVO    ,RMD      ,RMO3
USE YEMGEO   , ONLY : EDELX    ,EDELY

!     ------------------------------------------------------------------

IMPLICIT NONE

!*    Source grid description
!       NDATY/IPLAT : Number of latitudes (must be even)
!       NDATX/IPLON : Number of longitudes
!       JPNIV/IPNIV : Number of pressure levels
!       JPNCH/IPNCH : Number of fields
!       JPBY : 2 when (E)INTER2 or (E)INTER8 are used (NDATY even)
!              1 when (E)INTER4 or (E)INTER5 are used (NDATY odd, not coded)

!*    Successive versions :
!                NDATY=31,NDATX=2,JPNIV=32,JPNCH=7
!                NDATY=36,NDATX=2,JPNIV=40,JPNCH=7
!                NDATY=64,NDATX=2,JPNIV=26,JPNCH=7

INTEGER(KIND=JPIM) :: JPBX
INTEGER(KIND=JPIM) :: JPBY
INTEGER(KIND=JPIM) :: JPLEV
INTEGER(KIND=JPIM) :: JPNCH
INTEGER(KIND=JPIM) :: JPNIV
INTEGER(KIND=JPIM) :: JPNMOI

PARAMETER(JPNIV=26,JPNCH=7,JPBX=2,JPBY=2,JPNMOI=12,JPLEV=100)

! Input data
REAL(KIND=JPRB),ALLOCATABLE :: ZFLD (:,:,:),ZPD(:,:,:),ZAUX(:,:)
! Interpolated fields (C+I)
REAL(KIND=JPRB) :: ZC((NDGUXG-NDGUNG+1)*(NDLUXG-NDLUNG+1),JPNIV) ,&
  &ZP((NDGUXG-NDGUNG+1)*(NDLUXG-NDLUNG+1),JPNIV) ,&
  &ZS((NDGUXG-NDGUNG+1)*(NDLUXG-NDLUNG+1),NFLEVG)  
! Output fields (C+I+E or spectral)
REAL(KIND=JPRB) :: ZZWR(NGPTOTG,1)
! Scaling factors
REAL(KIND=JPRB) :: ZSCALE(JPNCH)

CHARACTER :: CLSUFF(JPNCH)*20,CLNOMC*16,CLNOMF*14,CLCOM*2,CLPR(1)*8

INTEGER(KIND=JPIM) :: ICH, ICO, IDATX, IDATY, IINF, ILCOM, ILEND, &
 & IARI, IARP, IMES, INIQ, INJQ, INSOUR, INUM, &
 & IPLAT, IPLON, IPNCH, IPNIV, IREP, ITFING, &
 & IXFING, IYFING, IZ, J, JC, JI, JJ, JL, JMOIS  
INTEGER(KIND=JPIM) :: INIV(1)

LOGICAL :: LLBI(1), LLIMST, LLWR(1), LLPA(1)

REAL(KIND=JPRB) :: ZEPS
REAL(KIND=JPRB) :: ZHOOK_HANDLE

!     ------------------------------------------------------------------

#include "abor1.intfb.h"
#include "cchien.intfb.h"
#include "ebicli.intfb.h"
#include "egeo923.intfb.h"
#include "einter8.intfb.h"
#include "intrv2.intfb.h"

!     ------------------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('EINCLIB',0,ZHOOK_HANDLE)
!     ------------------------------------------------------------------

!*    1. SET INITIAL VALUES.
!        -------------------

! Grids

IXFING=NDLUXG-NDLUNG+1
IYFING=NDGUXG-NDGUNG+1
ITFING=IXFING*IYFING

ICO=NPINT*NPINT
IF(LNOEXTZ) THEN
  INJQ=(NDGUXG-NDGUNG+1)*NPINT
  INIQ=(NDLUXG-NDLUNG+1)*NPINT
ELSE
  INJQ=NDGLG*NPINT
  INIQ=NDLON*NPINT
ENDIF

IDATX=NDATX+2*JPBX
IDATY=NDATY+2*JPBY
ILEND=NDATX*NDATY

CALL EGEO923

! Fields identifiers and scaling

DO JC=1,JPNCH
  WRITE(UNIT=CLSUFF(JC),FMT='(''OZONE.A'',I1)') JC
  ZSCALE(JC)=1.0_JPRB
  IF (JC == 1.OR.JC == 2.OR.JC == 5) ZSCALE(JC)=RMO3/RMD
  IF (JC == 6)                       ZSCALE(JC)=RMO3*10._JPRB/RNAVO
  IF (JC == 7)                       ZSCALE(JC)=.1_JPRB*RNAVO/RMD
ENDDO
CLPR(1)='S       '
LLBI(1)=.TRUE.
LLWR(1)=.TRUE.
LLPA(1)=.TRUE.

! ALADIN file characteristics

ZEPS=1.E-06_JPRB
INUM=3
IREP=0
CLNOMC='Const.Clim.Surfa'
LLIMST=.TRUE.
IMES=1
IARI=0
IARP=NFLEVG*JPNCH

!     ------------------------------------------------------------------
!*
!     2. LOOP ON THE MONTH.
!        ------------------

DO JMOIS=1,JPNMOI

! Open ALADIN file and check geometry

  WRITE (UNIT=CLNOMF,FMT='(''Const.Clim.'',I2.2)') JMOIS
  CALL FAITOU(IREP,INUM,.TRUE.,CLNOMF,'OLD',.TRUE.,LLIMST,&
   & IMES,IARP,IARI,CLNOMC)  

  IINF=-1
  CALL CCHIEN(CLNOMC,INUM,IINF)

! Open and check Source files

  INSOUR=10+JMOIS
  OPEN(INSOUR,FORM='UNFORMATTED')
  ILCOM=0
  CLCOM=' '
  READ(INSOUR) IPNCH
  WRITE(NULOUT,FMT='('' IPNCH '',I3)') IPNCH
  IF (IPNCH > JPNCH) CALL ABOR1('EINCLIB: TOO MANY FIELDS !')

! Loop on the fields

  DO JC=1,IPNCH

! Read field characteristics
    READ(INSOUR) ICH,IPNIV,IPLAT,IPLON

    WRITE(NULOUT,FMT=&
     & '('' ICH'',I3,'' IPNIV'',I3,'' IPLAT'',I4,'' IPLON'',I4)')&
     & ICH,IPNIV,IPLAT,IPLON  

    IF (IPNIV /= JPNIV.OR.IPLAT /= NDATY.OR.IPLON /= NDATX) THEN
      WRITE(NULOUT,FMT=&
       & '('' ICH'',I3,'' JPNIV'',I3,'' NDATY'',I4,'' NDATX'',I4)')&
       & ICH,JPNIV,NDATY,NDATX  
      CALL ABOR1('EINCLIB: BAD SIZE OF INPUT FIELDS !')
    ENDIF

! Read pressure levels (the same for all fields and months).
    ALLOCATE ( ZAUX (NDATY,JPNIV))
    READ (INSOUR) ZAUX

    IF (JC == 1 .AND. JMOIS == 1) THEN
      ALLOCATE (  ZPD (IDATX,IDATY,JPNIV) )
      DO JL=1,JPNIV
        DO JJ=1+JPBY,NDATY+JPBY
          DO JI=1+JPBX,NDATX+JPBX
            IZ=JJ-JPBY
            ZPD(JI,JJ,JL)=ZAUX(IZ,JL)
          ENDDO
        ENDDO
      ENDDO
    ENDIF

    DEALLOCATE ( ZAUX )

! Read field at each pressure level.
    ALLOCATE ( ZFLD (IDATX,IDATY,JPNIV) )
    ALLOCATE ( ZAUX (ILEND,1))

    DO JL=1,JPNIV
      READ (INSOUR) ZAUX
      DO JI=1+JPBX,NDATX+JPBX
        DO JJ=1+JPBY,NDATY+JPBY
          IZ=(JI-JPBX)+(JJ-1-JPBY)*NDATX
          ZFLD(JI,JJ,JL)=ZAUX(IZ,1)*ZSCALE(JC)
        ENDDO
      ENDDO
    ENDDO

    DEALLOCATE ( ZAUX )

! Horizontal interpolation (4 points)
    IF (JC == 1 .AND. JMOIS == 1) THEN
      CALL EINTER8(ZPD,IDATY,IDATX,IPNIV,ZP,IYFING,IXFING,ITFING,&
       & EDELX,EDELY,NPINT,ICO,NULOUT)  
    ENDIF

    CALL EINTER8(ZFLD,IDATY,IDATX,IPNIV,ZC,IYFING,IXFING,ITFING,&
     & EDELX,EDELY,NPINT,ICO,NULOUT)  

! Vertical interpolation (linear in pressure)
    CALL INTRV2(ZC,ZS,ITFING,IPNIV,NFLEVG,ZP,STPRE,ITFING,ITFING)

! Biperiodization and writing
    DO JL=1,NFLEVG
      DO J=1,ITFING
        ZZWR(J,1)=ZS(J,JL)
      ENDDO
      INIV(1)=JL
      CALL EBICLI(1,INIV,CLPR,CLSUFF(JC),INUM,ZZWR,LLBI,LLWR,LLPA)
    ENDDO
  ENDDO

! Closing files
  IF (JMOIS == 1) THEN
    CALL LFILAF (IREP,INUM,.TRUE.)
    LLIMST=.FALSE.
  ENDIF
  CALL FAIRME (IREP,INUM,'KEEP')

  CLOSE(INSOUR)

ENDDO

IF (ALLOCATED(ZFLD)) DEALLOCATE(ZFLD)
IF (ALLOCATED(ZPD)) DEALLOCATE(ZPD)

!     ------------------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('EINCLIB',1,ZHOOK_HANDLE)
END SUBROUTINE EINCLIB
