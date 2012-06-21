SUBROUTINE INCLI4


#include "tsmbkind.h"

USE YOMDIM   , ONLY : NDGL     ,NDGSA    ,NDGEN    ,NDLON    ,NFLEV    ,NSMAX
USE YOMCT0   , ONLY : NQUAD
USE YOMLUN   , ONLY : NULOUT
USE YOMCST   , ONLY : RG
USE YOMLEG   , ONLY : RMU
USE YOMGEM   , ONLY : NLOEN    ,NMEN     ,VALH     ,VBH      ,&
           &NSTTYP   ,NHTYP    ,RMUCEN   ,RLOCEN   ,RSTRET   ,VP00
USE YOMCLI   , ONLY : LIEEE    ,NPINT    ,NDATX    ,NDATY    ,&
           &NTPMER   ,NTPGLA   ,SMASK    ,SMANQ    ,SVEG     ,&
           &SFCZ0    ,STHER    ,SALBN    ,SALBX    ,SALBD    ,&
           &SRSMN    ,SRSMX    ,SRSMD    ,SZZ0U    ,SZZ0D

#ifdef DOC
!**** *INCLI4*

!     PURPOSE
!     -------

!     This routine calculates monthly climatological fields.

!**   INTERFACE
!     ---------

!     CALL INCLI4

!     METHOD
!     ------

!     This routine calculates 8 monthly fields :
!     - fraction of vegetation cover (1)
!     - g*cinetic roughness length   (2)
!     - albedo                       (3)
!     - leaf area index              (4)
!     - minimum surface resistance   (5)
!     - g*thermal roughness length   (6)
!     - g*cinetic roughness length : contribution from vegetation (7)
!     - albedo : contribution from vegetation                     (8)
!     The target grid is a Gaussian grid with rotation of the pole and "Schmidt"
!     stretching as well as -if asked- reduction of the number of grid points
!     towards the pole of the final representation.
!     Input data are global, and coming from units 11 to 15 :
!     - fraction of vegetation cover                (file veg_GL, unit 11)
!     - roughness length of vegetation              (file z0v_Gl, unit 12)
!     - albedo of vegetation                        (file alv_Gl, unit 13)
!     - leaf area index                             (file lai_GL, unit 14)
!     - minimum surface resistance                  (file rsm_GL, unit 15)
!     or from fixed climatological fields :
!     - maximum vegetation fraction        (initial value of 1)
!     - bare ground albedo (complementary) (------- ----- -- 2)
!     - g*roughness length of topography   (------- ----- -- 3)
!     - land use type
!     Fields are calculated with a mask, taking into account missing data.
!     A 4-point interpolation operator is used for all fields. The values on
!     the Gaussian grid are the averages of the values in the boxes (a box is
!     a part of the subgrid corresponding to a point of the Gaussian grid).
!     Ln(z0) and LAI/Rsmin are interpolated rather than z0 and Rsmin.
!     The fraction of vegetation cover is weighted by the fraction of land.
!     Vegetation characteristics are taken into account only as long as the
!     fraction of vegetation cover keeps significant.
!     The ratio of thermal to cinetic roughness length is fixed to 1/10 .
!     Coherence between fields computed in INCLI1,INCLI2,INCLI3 and INCLI4 is
!     checked. The output fields are added to or modified in the ARPEGE file.

!     EXTERNALS
!     ---------

!     GEO923
!     INTER8
!     INTER10
!     FA-LFI package (FAITOU,FACILE,FAIENC,LFILAF,FAIRME)
!     CHIEN
!     ABOR1
!     CHK923

!     AUTHORS
!     -------

!     D. Giard 97-03-13  from INCLIC and INCLICM

!     MODIFICATIONS
!     -------------
!     D. Giard 97-10-16 roughness length from vegetation and urbanisation
!     E. Bazile 98-03-04 : Use the final land-sea mask in EINTER10
!     P. Le Moigne 98-06-09 : optimization under LIEEE switch
!     Modified 98-08-10 by K. YESSAD: partial removal of LRPOLE option.
!       - LRPOLE has been removed from YOMCT0 and 'CALL CHIEN' (assumed to be F)
!       - The climatology read is still assumed to have poles.
!       - Call to POLADD and write poles on FA files is still made.
!     D. Giard 98-08-24 suppression of pole points (no pole written on file).
!     D. Giard 99-07-02 defaults for desertic areas
!     D. Giard 00-09-26 combining log(z0*) instead of z0*
!                       albedo of vegetation saved in clim file
!                       adjusting urbanisation to vegetation in part 2

#endif

IMPLICIT NONE

#ifdef DOC
! JPNVAR    : number of input datasets
! JPNVAR + 3: number of fields to be derived (monthly surface characteristics)
! JPBX/JPBY : number of extra longitudes/latitudes on each side of the data
!          grid required by interpolation (4 or 12 points -> 2/2)
#endif

!     LOCAL INTEGER PARAMETERS
INTEGER_M :: JPBX
INTEGER_M :: JPBY
INTEGER_M :: JPNVAR

PARAMETER(JPNVAR=5,JPBX=2,JPBY=2)


REAL_B :: ZVEG(NDATX,NDATY),ZZ0V(NDATX,NDATY),ZALV(NDATX,NDATY)&
        &,ZLAI(NDATX,NDATY),ZRSM(NDATX,NDATY)
REAL_B :: ZRES(NDGL*NDLON,-2:JPNVAR+3)
REAL_B :: ZFLD(NDATX+2*JPBX,NDATY+2*JPBY,JPNVAR,2),ZLSR(NDGL*NDLON)&
        &,ZCMP(NDGL*NDLON,JPNVAR,2),ZCMS(NDGL*NDLON,JPNVAR,2)&
        &,ZBO(NDGL+1),ZLONG(NDGL),ZMU(NDGL*NDLON),ZSLA(NDGL*NPINT)&
        &,ZSLO(NDLON*NPINT,NDGL),ZCLO(NDLON*NPINT,NDGL)
REAL_B ,ALLOCATABLE :: ZAUX(:)
CHARACTER CLPREF(-2:JPNVAR+3)*8,CLSUFF(-2:JPNVAR+3)*12
CHARACTER CLNOMC*16,CLNOMF*10,CLFORM*12

!     LOCAL INTEGER SCALARS
INTEGER_M :: IARI, IARP, ICO, IDATX, IDATY, IFLD, IINF,&
             &IIQ, IJQ, ILEND, ILENE, ILENT, IMES, INIV, &
             &INUM, IREP, IV, IX, IY, IZ, J, JJ

!     LOCAL LOGICAL SCALARS
LOGICAL :: LLCOSP, LLIMST, LLNOVEG, LLPOLE

!     LOCAL REAL SCALARS
REAL_B :: Z0D, Z0U, Z0V, ZA, ZEPS, ZFZ, ZL, ZR, ZU, ZV, ZVI


!     ------------------------------------------------------------------

!     1. SET INITIAL VALUES.
!        -------------------


!     1.1 Dimensions for data and interpolation.

ICO=NPINT*NPINT
IJQ=NDGL*NPINT
IIQ=NDLON*NPINT
ILENT=NDGL*NDLON
IDATX=NDATX+2*JPBX
IDATY=NDATY+2*JPBY
ILEND=IDATX*IDATY

!     1.2 Type of data files.

IF (LIEEE) THEN
  CLFORM='UNFORMATTED'
ELSE
  CLFORM='FORMATTED'
ENDIF

!     1.3 Model grid.

ILENE=0
CALL GEO923(NPINT,ILENE,ZBO,ZLONG,ZMU,ZSLA,ZSLO,ZCLO)

!     1.4 Miscellaneous.

ZFZ= SFCZ0*RG
Z0U= LOG(SZZ0U)
Z0D= LOG(SZZ0D)

!     ------------------------------------------------------------------

!     2. READING DATA.
!        -------------

IF (LIEEE) THEN
  ALLOCATE (ZAUX(NDATX*NDATY))
ENDIF

!    2.1 Datasets

OPEN(UNIT=11,FILE='veg_GL',FORM=CLFORM)
IF (LIEEE) THEN
  READ(11)ZAUX
  DO JJ=1,NDATY
    DO J=1,NDATX
      IZ=J+(JJ-1)*NDATX
      ZVEG(J,JJ)=ZAUX(IZ)
    ENDDO
  ENDDO
ELSE
  READ(11,*) ((ZVEG(J,JJ),J=1,NDATX),JJ=1,NDATY)
ENDIF
CLOSE(11)

OPEN(UNIT=12,FILE='z0v_GL',FORM=CLFORM)
IF (LIEEE) THEN
  READ(12)ZAUX
  DO JJ=1,NDATY
    DO J=1,NDATX
      IZ=J+(JJ-1)*NDATX
      ZZ0V(J,JJ)=ZAUX(IZ)
    ENDDO
  ENDDO
ELSE
  READ(12,*) ((ZZ0V(J,JJ),J=1,NDATX),JJ=1,NDATY)
ENDIF
CLOSE(12)

OPEN(UNIT=13,FILE='alv_GL',FORM=CLFORM)
IF (LIEEE) THEN
  READ(13)ZAUX
  DO JJ=1,NDATY
    DO J=1,NDATX
      IZ=J+(JJ-1)*NDATX
      ZALV(J,JJ)=ZAUX(IZ)
    ENDDO
  ENDDO
ELSE
  READ(13,*) ((ZALV(J,JJ),J=1,NDATX),JJ=1,NDATY)
ENDIF
CLOSE(13)

OPEN(UNIT=14,FILE='lai_GL',FORM=CLFORM)
IF (LIEEE) THEN
  READ(14)ZAUX
  DO JJ=1,NDATY
    DO J=1,NDATX
      IZ=J+(JJ-1)*NDATX
      ZLAI(J,JJ)=ZAUX(IZ)
    ENDDO
  ENDDO
ELSE
  READ(14,*) ((ZLAI(J,JJ),J=1,NDATX),JJ=1,NDATY)
ENDIF
CLOSE(14)

OPEN(UNIT=15,FILE='rsm_GL',FORM=CLFORM)
IF (LIEEE) THEN
  READ(15)ZAUX
  DO JJ=1,NDATY
    DO J=1,NDATX
      IZ=J+(JJ-1)*NDATX
      ZRSM(J,JJ)=ZAUX(IZ)
    ENDDO
  ENDDO
ELSE
  READ(15,*) ((ZRSM(J,JJ),J=1,NDATX),JJ=1,NDATY)
ENDIF
CLOSE(15)

IF (LIEEE) THEN
  DEALLOCATE (ZAUX)
ENDIF

!    2.2 Arpege file (land use type, initial values for some fields)

INUM=3
IREP=0
IARI=0
IARP=27
IMES=1
CLNOMF='Const.Clim'
CLNOMC='Const.Clim.Surfa'
LLIMST=.TRUE.

IINF=-1
ZEPS=1.E-10_JPRB
LLPOLE=.TRUE.

INIV=0
LLCOSP=.FALSE.

CALL FAITOU(IREP,INUM,.TRUE.,CLNOMF,'OLD',.TRUE.,LLIMST,&
           &IMES,IARP,IARI,CLNOMC)
CALL CHIEN(CLNOMC,NSTTYP,RMUCEN,RLOCEN,RSTRET,NSMAX,&
          &NDGL,NDLON,NLOEN,NMEN,RMU,NHTYP,NFLEV,VP00,VALH,VBH,&
          &NQUAD,IINF,NDGSA,NDGEN,ZEPS,LLPOLE,NULOUT)
IF (LLPOLE) CALL ABOR1(' CLIM. FILES MUST NOT HAVE POLES !')

CLSUFF(-2)='PROP.URBANIS'
CLSUFF(-1)='PROP.TERRE  '
CLSUFF( 0)='IND.VEG.DOMI'
CLSUFF( 1)='PROP.VEGETAT'
CLSUFF( 2)='Z0.FOIS.G   '
CLSUFF( 3)='ALBEDO      '
DO J=-2,3
  CLPREF(J)='SURF    '
  CALL FACILE(IREP,INUM,CLPREF(J),INIV,CLSUFF(J),ZRES(1,J),LLCOSP)
ENDDO
CALL FACILE(IREP,INUM,'SURF',INIV,'IND.TERREMER',ZLSR,LLCOSP)
DO J=1,ILENE
  ZLSR(J)=_ONE_-ZLSR(J)
ENDDO

!     ------------------------------------------------------------------

!     3. INTERPOLATION OF FIELDS.
!     ---------------------------


!     3.1 Definition of masks and fields

LLNOVEG=.FALSE.
DO JJ=JPBY+1,JPBY+NDATY
  DO J=JPBX+1,JPBX+NDATX
    IX=J -JPBX
    IY=JJ-JPBY

!  Vegetation fraction
    IF (ZVEG(IX,IY) <= SMANQ) THEN
      ZFLD(J,JJ,1,1)= _ONE_
    ELSE
      ZFLD(J,JJ,1,1)= _ZERO_
    ENDIF
    ZFLD(J,JJ,1,2)= ZVEG(IX,IY)
    LLNOVEG= ZVEG(IX,IY) < SVEG

!  Roughness length
    IF ( LLNOVEG .OR. (ZZ0V(IX,IY) < ZEPS) ) THEN
      ZFLD(J,JJ,2,1)= _ONE_
      ZFLD(J,JJ,2,2)= SMANQ -_ONE_
    ELSE
      ZFLD(J,JJ,2,1)= _ZERO_
      ZFLD(J,JJ,2,2)= LOG(ZZ0V(IX,IY))
    ENDIF

!  Albedo
    IF ( LLNOVEG .OR. (ZALV(IX,IY) <= SMANQ) ) THEN
      ZFLD(J,JJ,3,1)= _ONE_
    ELSE
      ZFLD(J,JJ,3,1)= _ZERO_
    ENDIF
    ZFLD(J,JJ,3,2)= ZALV(IX,IY)

!  Leaf area index and minimum surface resistance
    IF ( LLNOVEG .OR.(ZLAI(IX,IY) <= SMANQ) .OR. (ZRSM(IX,IY) < ZEPS) ) THEN
      ZFLD(J,JJ,4,1)= _ONE_
      ZFLD(J,JJ,5,1)= _ONE_
      ZFLD(J,JJ,4,2)= SMANQ -_ONE_
      ZFLD(J,JJ,5,2)= SMANQ -_ONE_
    ELSE
      ZFLD(J,JJ,4,1)= _ZERO_
      ZFLD(J,JJ,5,1)= _ZERO_
      ZFLD(J,JJ,4,2)= ZLAI(IX,IY)
      ZFLD(J,JJ,5,2)= ZLAI(IX,IY)/ZRSM(IX,IY)
    ENDIF
  ENDDO
ENDDO

!     3.2 Interpolation of masks (missing or suspect data)

IFLD=JPNVAR
CALL INTER8(NDGL,NDLON,IDATY,IDATX,IFLD,NPINT,ILENE,ICO,IJQ,IIQ,&
           &NLOEN(1),ILENT,ZCMP(1,1,1),ZFLD(1,1,1,1),&
           &ZSLA,ZSLO,ZCLO)

!     3.3 Interpolation of fields, each with its own mask

IFLD=1
DO J=1,JPNVAR
  CALL INTER10(NDGL,NDLON,IDATY,IDATX,IFLD,NPINT,ILENE,ICO,IJQ,IIQ,&
              &NLOEN(1),ILENT,ZCMP(1,J,2),ZCMS(1,J,2),ZFLD(1,1,J,2),&
              &ZSLA,ZSLO,ZCLO,&
              &ZFLD(1,1,J,1),ZCMP(1,J,1),ZLSR(1),ZCMS(1,J,1),SMASK)
ENDDO

!     3.4 Modification (1-3) or creation (4-6) of ARPEGE fields

DO J=1,ILENE

!  First define initial value

!  Vegetation fraction
  IF (ZCMP(J,1,2) <= SMANQ) THEN
    ZV= ZCMS(J,1,2)
  ELSE
    ZV= ZCMP(J,1,2)
  ENDIF
  ZVI= MAX(_ZERO_,MIN(_ONE_,ZV))
  ZV= MIN(ZRES(J,1),ZVI*ZRES(J,-1))

!  Log of roughness length
  IF (ZCMP(J,2,2) <= SMANQ) THEN
    Z0V= ZCMS(J,2,2)
  ELSE
    Z0V= ZCMP(J,2,2)
  ENDIF

!  Albedo
  IF (ZCMP(J,3,2) <= SMANQ) THEN
    ZA= ZCMS(J,3,2)
  ELSE
    ZA= ZCMP(J,3,2)
  ENDIF
  ZA= MIN(SALBX,MAX(SALBN,ZA))

!  Leaf area index
  IF (ZCMP(J,4,2) <= SMANQ) THEN
    ZL= ZCMS(J,4,2)
  ELSE
    ZL= ZCMP(J,4,2)
  ENDIF
  ZL= MAX(_ZERO_,ZL)

!  Minimum surface resistance
  IF (ZCMP(J,5,2) <= SMANQ) THEN
    ZR= ZCMS(J,5,2)
  ELSE
    ZR= ZCMP(J,5,2)
  ENDIF
  ZR= ZL/MAX(ZR,ZEPS)

!  Then correct according to land-use type

!  Set values over sea (no vegetation, albedo and roughness unchanged)
  IV= NINT(ZRES(J,0))
  IF (IV == NTPMER) THEN
    ZRES(J,1)= _ZERO_
    ZRES(J,4)= _ZERO_
    ZRES(J,5)= SRSMX
    ZRES(J,6)= ZRES(J,2)
    ZRES(J,7)= _ZERO_
    ZRES(J,8)= SALBN
  ELSE

!  Correct if vegetation cover is not significant
    IF ((IV == NTPGLA).OR.(ZVI < SVEG)) THEN
      ZV = _ZERO_
      Z0V= SZZ0D
      ZA = SALBN
      ZL = _ZERO_
      ZR = SRSMD
    ENDIF

!  Roughness length :
!  contributions from vegetation, urban areas and desert ; scaling
    ZU = ZRES(J,-2)
    Z0V= ZV*Z0V + ZU*Z0U + (_ONE_-ZU-ZV)*Z0D
    Z0V= ZFZ*EXP(Z0V)

!  Final values
    ZRES(J,1)= ZV
    ZRES(J,2)= SQRT(ZRES(J,2)**2 + Z0V**2)
    ZRES(J,3)= MIN(SALBX,MAX(SALBN,(_ONE_-ZV)*ZRES(J,3)+ZV*ZA))
    ZRES(J,4)= ZL
    ZRES(J,5)= MIN(SRSMX,MAX(SRSMN,ZR))
    ZRES(J,6)= ZRES(J,2)*STHER
    ZRES(J,7)= Z0V
    ZRES(J,8)= ZA
  ENDIF

ENDDO

!     ------------------------------------------------------------------

!     4. WRITING FIELDS IN ARPEGE FILE, THEN CHECKING.
!     ------------------------------------------------


CLPREF(4)='SURF    '
CLPREF(5)='SURF    '
CLPREF(6)='SURF    '
CLPREF(7)='SURF    '
CLPREF(8)='SURF    '
CLSUFF(4)='IND.FOLIAIRE'
CLSUFF(5)='RESI.STO.MIN'
CLSUFF(6)='GZ0.THERM   '
CLSUFF(7)='Z0VEG.FOIS.G'
CLSUFF(8)='ALBEDO.VEG  '

DO J=1,JPNVAR+3
  CALL FAIENC(IREP,INUM,CLPREF(J),INIV,CLSUFF(J),ZRES(1,J),LLCOSP)
ENDDO

CALL CHK923(INUM)

CALL LFILAF(IREP,INUM,.TRUE.)
CALL FAIRME(IREP,INUM,'KEEP')

!     ------------------------------------------------------------------

RETURN
END SUBROUTINE INCLI4
