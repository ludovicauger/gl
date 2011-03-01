SUBROUTINE EINCLIR

!**** *EINCLIR*

!     PURPOSE.
!     --------

!      Interpolation or computation of aerosol fields

!**   INTERFACE.
!     ----------

!     CALL EINCLIR

!     METHOD.
!     -------

!      The data are read on unit 11, if available, then interpolated.
!      Else, fields are derived from surface characteristics.
!      Finally they are written on ALADIN clim file (unit 3).

!     EXTERNALS.
!     ----------

!     ABOR1
!     EGEO923
!     EINTER2
!     EBICLI
!     ELECI
!     ELISLAP
!     FA-LFI package (FAITOU,LFILAF,FAIRME)
!     CCHIEN

!     AUTHORS.
!     --------

!         D. GIARD SEPT. 00 FROM INCLIR.

!     MODIFICATIONS.
!     --------------
!    R. El Khatib : 01-12-06 Cleaning sm variables
!        Modified 00-10-19 by D. Giard : modifications from R. Mladek (97)
!                        CAUTION : scaling should be checked in this case!
!        M.Hamrud      01-Oct-2003 CY28 Cleaning
! S. Ivatek-Sahdan: 04-11-30 Cleaning GOTO pre29
!        D. Giard 05-04-07 new call to EBICLI
!     A. Trojakova : 30/05/2006 new argument for ELISLAP
!                    due to Bf for map factor addressing on multiproc
! S. Ivatek-Sahdan: 06-07-10 map factor for ELISLAP just for (C+I)
!     ------------------------------------------------------------------

USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK

USE YEMGEO   , ONLY : EDELX    ,EDELY
USE YOMCLI   , ONLY : NPINT    ,NDATX    ,NDATY    ,LIEEE    ,&
 & NTPMER   ,NTPLAC   ,NTPGLA   ,NTPDES   ,SALBB    ,&
 & SVEG     ,SMASK      
USE YOMDIM   , ONLY : NDGUNG   ,NDGUXG   ,NDLUNG   ,NDLUXG   ,&
 & NDGLG    ,NDLON  ,LNOEXTZ
USE YOMGEM   , ONLY : NGPTOTG
USE YOMLUN   , ONLY : NULOUT
USE YOMGC    , ONLY : GM

!     ------------------------------------------------------------------

IMPLICIT NONE

!     JPBY : Extra-latitudes
!          2 when INTER2 or INTER3 are used (even NDATY)
!          1 when INTER4 or INTER5 are used (odd  NDATY)
!     JPNCH: Number of fields to be processed.
INTEGER(KIND=JPIM) :: JPBX
INTEGER(KIND=JPIM) :: JPBY
INTEGER(KIND=JPIM) :: JPNCH

PARAMETER (JPBX=2,JPBY=2,JPNCH=4)

! Output array (C+I+E)
REAL(KIND=JPRB) :: ZS(NGPTOTG,JPNCH),ZPORT(JPNCH)
! Smoothing geometry (C+I):
REAL(KIND=JPRB) :: ZGM(NGPTOTG)

REAL(KIND=JPRB),ALLOCATABLE :: ZFLD(:,:), ZRES(:), ZZLA(:), ZZLO(:)
REAL(KIND=JPRB),ALLOCATABLE :: ZDUM(:), ZURB(:), ZVGX(:), ZITP(:), ZALB(:)

INTEGER(KIND=JPIM) :: INIVL(JPNCH),ILISSE(JPNCH)
LOGICAL :: LLBIP(JPNCH),LLWRI(JPNCH),LLPAC(JPNCH)
CHARACTER :: CLPRE(JPNCH)*8,CLSUF(JPNCH)*12
CHARACTER :: CLNOMC*16, CLNOMF*10, CLFORM*12

INTEGER(KIND=JPIM) :: IARI, IARP, ICO, IDATX, IDATY, IFLD, IINF, IMES, INIV, &
 & INUM, IOS, IREP, ITP, ITFING, IXFING, IYFING, J, JF, JJ ,JY, &
 & ISTARTCIE, ISTARTCI, IENDCIE, IENDCI

LOGICAL :: LLIMST, LLDATA, LLOPEN

REAL(KIND=JPRB) :: ZSCALE, ZURBN
REAL(KIND=JPRB) :: ZHOOK_HANDLE

!     ------------------------------------------------------------------

#include "abor1.intfb.h"
#include "cchien.intfb.h"
#include "ebicli.intfb.h"
#include "egeo923.intfb.h"
#include "einter2.intfb.h"
#include "eleci.intfb.h"
#include "elislap.intfb.h"

!     ------------------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('EINCLIR',0,ZHOOK_HANDLE)
!     ------------------------------------------------------------------
!*
!     1. SET INITIAL VALUES.
!        -------------------

ZSCALE=1._JPRB
ZURBN=5.E-3_JPRB

!     Grids.

ICO=NPINT*NPINT
IDATX=NDATX+2*JPBX
IDATY=NDATY+2*JPBY
IXFING=NDLUXG-NDLUNG+1
IYFING=NDGUXG-NDGUNG+1
ITFING=IXFING*IYFING

CALL EGEO923

!     Aladin fields

INIV=0
DO J=1,JPNCH
  INIVL(J) =0
  IF(LNOEXTZ) THEN
    LLBIP(J)=.FALSE.
  ELSE
    LLBIP(J)=.TRUE.
  ENDIF
  LLWRI(J)=.TRUE.
  LLPAC(J)=.TRUE.
  CLPRE(J)='SURF'
ENDDO
CLSUF(1)='AEROS.SEA   '
CLSUF(2)='AEROS.LAND  '
CLSUF(3)='AEROS.URBAN '
CLSUF(4)='AEROS.DESERT'
DO JF=1,JPNCH
  DO J=1,NGPTOTG
    ZS(J,JF)=0.0_JPRB
  ENDDO
ENDDO

!     Smoothing is allways done on just one CPU
!     reordering of in this case GM(C+I+E) to ZGM(C+I)

DO JY=1,NDGUXG-NDGUNG+1
  ISTARTCIE=(JY+NDGUNG-2)*NDLON+NDLUNG
  IENDCIE=(JY+NDGUNG-2)*NDLON+NDLUXG
  ISTARTCI=(JY-1)*(NDLUXG-NDLUNG+1)+1
  IENDCI=JY*(NDLUXG-NDLUNG+1)
  ZGM(ISTARTCI:IENDCI)=GM(ISTARTCIE:IENDCIE)
ENDDO

!     Smoothing of aerosols (to be tuned)

ILISSE(1)=30
ILISSE(2)=40
ILISSE(3)=10
ILISSE(4)=30
ZPORT(1)=1.E+6_JPRB
ZPORT(2)=1.E+6_JPRB
ZPORT(3)=1.E+6_JPRB
ZPORT(4)=1.E+6_JPRB

!     ALADIN file identifiers

INUM=3
IREP=0
IARI=0
IARP=1
CLNOMF='Const.Clim'
CLNOMC='Const.Clim.Surfa'
LLIMST=.TRUE.
IMES=1

IINF=0

!     Data type

IF (LIEEE) THEN
  CLFORM='UNFORMATTED'
  CALL ABOR1('EINCLIR : INPUT FILES NOT YET READY !')
ELSE
  CLFORM='FORMATTED'
ENDIF

!     ------------------------------------------------------------------
!*
!     2. OPEN FILES.
!        -----------

!     ALADIN clim file

CALL FAITOU(IREP,INUM,.TRUE.,CLNOMF,'OLD',.TRUE.,LLIMST,&
 & IMES,IARP,IARI,CLNOMC)  
CALL CCHIEN(CLNOMC,INUM,IINF)

!     External input data (if any)

LLDATA=.FALSE.
LLOPEN=.FALSE.
IOS= 0
INQUIRE(FILE='aero_GL',IOSTAT=IOS,EXIST=LLDATA,OPENED=LLOPEN)
LLDATA= LLDATA .AND. (IOS == 0) .AND. .NOT.LLOPEN

IF (LLDATA) THEN
  OPEN(UNIT=11,FILE='aero_GL',FORM=CLFORM)

!     ------------------------------------------------------------------
!*
!     3. READ AND INTERPOLATE DATA.
!        --------------------------

  WRITE(NULOUT,'('' EINCLIR : AEROSOL FIELDS INTERPOLATED'')')

!     Allocate temporary space

  ALLOCATE ( ZFLD(IDATX,IDATY) )
  ALLOCATE ( ZZLA(NDATY) )
  ALLOCATE ( ZZLO(NDATX) )
  ALLOCATE ( ZRES(ITFING) )

!     Read file header

  READ(11,9901) ZZLA
  READ(11,9901) ZZLO
  9901 FORMAT(5F15.4)

!     Loop on fields

  DO JF=1,JPNCH

    ZFLD(:,:)=0.0_JPRB
    ZRES(:)=0.0_JPRB

!     Read data

    DO JJ=JPBY+NDATY,JPBY+1,-1
      READ (11,9902) (ZFLD(J,JJ),J=JPBX+1,JPBX+NDATX)
    ENDDO

!     Horizontal interpolation (12 points)

    IFLD=1
    CALL EINTER2(ZFLD,IDATY,IDATX,IFLD,ZRES,IYFING,IXFING,ITFING,&
     & EDELX,EDELY,NPINT,ICO,NULOUT)  

!     Copy and scale interpolated data

    DO J=1,ITFING
      ZS(J,JF)=MAX(0.0_JPRB,ZRES(J)/ZSCALE)
    ENDDO

  ENDDO
  9902 FORMAT(12F10.6)

!     Deallocate temporary space

  DEALLOCATE ( ZRES )
  DEALLOCATE ( ZFLD )
  DEALLOCATE ( ZZLA )
  DEALLOCATE ( ZZLO )

!     Close input file

  CLOSE(11)

ELSE

!     ------------------------------------------------------------------
!*
!     4. COMPUTE FIELDS
!        ---------------

  WRITE(NULOUT,'('' EINCLIR : AEROSOL FIELDS COMPUTED'')')

!     Allocate temporary space

  ALLOCATE ( ZDUM(ITFING) )
  ALLOCATE ( ZURB(ITFING) )
  ALLOCATE ( ZVGX(ITFING) )
  ALLOCATE ( ZITP(ITFING) )
  ALLOCATE ( ZALB(ITFING) )

!     Read surface characteristics

  CALL ELECI(IREP,INUM,'SURF',INIV,'PROP.URBANIS',ZURB,NULOUT)
  CALL ELECI(IREP,INUM,'SURF',INIV,'PROP.VEG.MAX',ZVGX,NULOUT)
  CALL ELECI(IREP,INUM,'SURF',INIV,'IND.VEG.DOMI',ZITP,NULOUT)
  CALL ELECI(IREP,INUM,'SURF',INIV,'ALBEDO      ',ZALB,NULOUT)

!     Compute and smooth aerosols distribution

  DO J=1,ITFING
    ZDUM(J)=0.
    ITP=NINT(ZITP(J))
    IF (ZURB(J) > ZURBN) &
     & ZS(J,3)=1.0_JPRB
    IF ((ITP == NTPMER .OR. ITP == NTPLAC) .AND. ZALB(J) < SALBB) &
     & ZS(J,1)= 1.0_JPRB  
    IF (ITP /= NTPMER .AND. ITP /= NTPLAC .AND. ITP /= NTPGLA) &
     & ZS(J,2)= 1.0_JPRB  
    IF (ITP == NTPDES .AND. ZVGX(J) < SVEG ) &
     & ZS(J,4)= 1.0_JPRB   
  ENDDO

  DO JF=1,JPNCH
    DO J=1,ILISSE(JF)
      CALL ELISLAP(ZS(1:ITFING,JF),IYFING,IXFING,ITFING,ZDUM,ZGM, &
       & SMASK,ZPORT(JF))
    ENDDO
  ENDDO     

!     Deallocate temporary space

  DEALLOCATE ( ZDUM )
  DEALLOCATE ( ZURB )
  DEALLOCATE ( ZVGX )
  DEALLOCATE ( ZITP )
  DEALLOCATE ( ZALB )

ENDIF

!     ------------------------------------------------------------------
!*
!     5. WRITE FIELDS.
!        -------------

!     Biperiodize and write fields

IFLD=JPNCH
CALL EBICLI(IFLD,INIVL,CLPRE,CLSUF,INUM,ZS,LLBIP,LLWRI,LLPAC)

!     Close ALADIN clim file

CALL LFILAF (IREP,INUM,.TRUE.)
CALL FAIRME (IREP,INUM,'KEEP')

!     ------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('EINCLIR',1,ZHOOK_HANDLE)
END SUBROUTINE EINCLIR
