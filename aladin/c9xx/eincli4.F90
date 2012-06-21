SUBROUTINE EINCLI4


#include "tsmbkind.h"

USE YEMGEO   , ONLY : EDELX    ,EDELY
USE YOMCLI   , ONLY : LIEEE    ,NPINT    ,NDATX    ,NDATY    ,&
           &NTPMER   ,NTPGLA   ,SMASK    ,SMANQ    ,SVEG     ,&
           &SFCZ0    ,STHER    ,SALBN    ,SALBX    ,SALBD    ,&
           &SRSMN    ,SRSMX    ,SRSMD    ,SZZ0U    ,SZZ0D
USE YOMCST   , ONLY : RG
USE YOMDIM   , ONLY : NDGUN    ,NDGUX    ,NDLUN    ,NDLUX    ,NDGL     ,NDLON
USE YOMLUN   , ONLY : NULOUT

#ifdef DOC
!**** *EINCLI4*

!     PURPOSE
!     -------

!     This routine calculates monthly climatological fields.

!**   INTERFACE
!     ---------

!     CALL EINCLI4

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
!     The target grid is a regular grid (geographical or in plane projection)
!     with possible rotation of the pole.

!     Input data are global, and coming from units 11 to 15 :
!     ALL input fields are organized from 0 to 360 deg in longitude
!                                    from N to S in latitude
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
!     Coherence between fields computed in EINCLI1,EINCLI2,EINCLI3 and EINCLI4
!     is checked. The output fields are added to or modified in the ARPEGE file.

!     EXTERNALS
!     ---------

!     CCHIEN
!     EGEO923
!     EINTER8
!     EINTER10
!     EBICLI (previously EBIEN)
!     ELECI
!     FA-LFI package (FAITOU,LFILAF,FAIRME)
!     ECHK923

!     AUTHORS
!     -------

!     L. Gerard 3/06/1997 from INCLI4 and EINCLIC

!     MODIFICATIONS
!     -------------
!     D. Giard & G. Radnoti 04/09/97 : case of no missing data over the domain
!     D. Giard 97-10-16 roughness length from vegetation and urbanisation
!     D. Giard 97-11-07 call to EGEO923
!     D. Giard 97-12-12 call to ECHK923
!     E. Bazile 98-03-04 : Use the final land-sea mask in EINTER10
!     P. Le Moigne 98-04-02 : Modify intersection between mask and domain.
!     P. Le Moigne 98-05-14 : new way of reading binary data.
!     D. Iorgulescu 98-10-07 : EBICLI replace EBIEN, the fields are passed to
!                     the new EBICLI subroutine for biperiodicisation & writing
!     D. Giard 99-07-02 case of hardly any land
!     D. Giard 00-09-26 combining log(z0*) instead of z0*
!                       albedo of vegetation saved in clim file
!                       adjusting urbanisation to vegetation in part 2

#endif

IMPLICIT NONE

!------------------------------------------------------------------------
! Additional Parameters:
!------------------------------------------------------------------------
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

!     LOCAL ARRAYS
! Input grid geometry:
REAL_B :: ZALV(NDATX,NDATY),ZLAI(NDATX,NDATY),ZRSM(NDATX,NDATY)&
        &,ZVEG(NDATX,NDATY),ZZ0V(NDATX,NDATY)
! ZFLD needs 2 empty rows / columns at each border for interpolation routines:
REAL_B :: ZFLD(NDATX+2*JPBX,NDATY+2*JPBY,JPNVAR,2)
! Final grid geometry (C+I):
REAL_B :: ZRES((NDGUX-NDGUN+1)*(NDLUX-NDLUN+1),-3:JPNVAR+3)&
        &,ZCMP((NDGUX-NDGUN+1)*(NDLUX-NDLUN+1),JPNVAR,2)&
        &,ZCMS((NDGUX-NDGUN+1)*(NDLUX-NDLUN+1),JPNVAR,2)
! Total grid (C+I+E) for EBICLI
REAL_B :: ZEXT(NDLON*NDGL,0:JPNVAR+3)

REAL_B :: ZDEF(JPNVAR)
REAL_B ,ALLOCATABLE :: ZAUX(:)

CHARACTER CLPREF(-3:JPNVAR+3)*8,CLSUFF(-3:JPNVAR+3)*12
CHARACTER CLFORM*12,CLNOMC*16,CLNOMF*10
LOGICAL LLBIP(0:JPNVAR+3),LLWRI(0:JPNVAR+3)
INTEGER_M :: INIVL(0:JPNVAR+3)

!     LOCAL INTEGER SCALARS
INTEGER_M :: IARI, IARP, ICO, IDATX, IDATY, IFLD, IINF,&
             &IMES, IMSKI, IMSKR, INIV, INUM, IREP, ITFING, &
             &IV, IX, IXFING, IY, IYFING, IZ, J, JC, JF, JJ

!     LOCAL LOGICAL SCALARS
LOGICAL :: LLIMST, LLNOVEG

!     LOCAL REAL SCALARS
REAL_B :: Z0D, Z0U, Z0V, ZA, ZEPS, ZEPX, ZFZ, ZL, ZR, ZU, ZV, ZVI


!------------------------------------------------------------------------

!     1. SET INITIAL VALUES.
!        -------------------


!     1.1 Dimensions for data and interpolation.

ICO=NPINT*NPINT
! initial grid:
IDATX=NDATX+2*JPBX
IDATY=NDATY+2*JPBY
! final grid:
IXFING=NDLUX-NDLUN+1
IYFING=NDGUX-NDGUN+1
ITFING=IXFING*IYFING

!     1.2 Type of data files.

IF (LIEEE) THEN
  CLFORM='UNFORMATTED'
ELSE
  CLFORM='FORMATTED'
ENDIF

!     1.3 Geometry : initialize YEMCLI and YOMDIL

CALL EGEO923

!     1.4 Final biperiodization and writing

DO J=0,JPNVAR+3
  LLBIP(J)=.TRUE.
  LLWRI(J)=.TRUE.
  INIVL(J)=0
ENDDO
LLBIP(0)=.FALSE.
LLWRI(0)=.FALSE.

DO JC=0,JPNVAR+3
  DO J=1,NDGL*NDLON
    ZEXT(J,JC)=_ZERO_
  ENDDO
ENDDO

!     1.5 Default values

! Vegetation fraction
ZDEF(1)=_ZERO_
! Roughness length of vegetation
ZDEF(2)=SZZ0D
! Albedo of vegetation
ZDEF(3)=SALBD
! Leaf Area Index
ZDEF(4)=_ZERO_
! Minimum surface resistance
ZDEF(5)=SRSMD

!     1.6 Miscellaneous.

ZFZ= SFCZ0*RG
Z0U= LOG(SZZ0U)
Z0D= LOG(SZZ0D)

ZEPS=0.1_JPRB
ZEPX=1.E-10_JPRB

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
  DO JJ=NDATY,1,-1
    DO J=1,NDATX
      IZ=J+(NDATY-JJ)*NDATX
      ZVEG(J,JJ)=ZAUX(IZ)
    ENDDO
  ENDDO
ELSE
  READ(11,*) ((ZVEG(J,JJ),J=1,NDATX),JJ=NDATY,1,-1)
ENDIF
CLOSE(11)

OPEN(UNIT=12,FILE='z0v_GL',FORM=CLFORM)
IF (LIEEE) THEN
  READ(12)ZAUX
  DO JJ=NDATY,1,-1
    DO J=1,NDATX
      IZ=J+(NDATY-JJ)*NDATX
      ZZ0V(J,JJ)=ZAUX(IZ)
    ENDDO
  ENDDO
ELSE
  READ(12,*) ((ZZ0V(J,JJ),J=1,NDATX),JJ=NDATY,1,-1)
ENDIF
CLOSE(12)

OPEN(UNIT=13,FILE='alv_GL',FORM=CLFORM)
IF (LIEEE) THEN
  READ(13)ZAUX
  DO JJ=NDATY,1,-1
    DO J=1,NDATX
      IZ=J+(NDATY-JJ)*NDATX
      ZALV(J,JJ)=ZAUX(IZ)
    ENDDO
  ENDDO
ELSE
  READ(13,*) ((ZALV(J,JJ),J=1,NDATX),JJ=NDATY,1,-1)
ENDIF
CLOSE(13)

OPEN(UNIT=14,FILE='lai_GL',FORM=CLFORM)
IF (LIEEE) THEN
  READ(14)ZAUX
  DO JJ=NDATY,1,-1
    DO J=1,NDATX
      IZ=J+(NDATY-JJ)*NDATX
      ZLAI(J,JJ)=ZAUX(IZ)
    ENDDO
  ENDDO
ELSE
  READ(14,*) ((ZLAI(J,JJ),J=1,NDATX),JJ=NDATY,1,-1)
ENDIF
CLOSE(14)

OPEN(UNIT=15,FILE='rsm_GL',FORM=CLFORM)
IF (LIEEE) THEN
  READ(15)ZAUX
  DO JJ=NDATY,1,-1
    DO J=1,NDATX
      IZ=J+(NDATY-JJ)*NDATX
      ZRSM(J,JJ)=ZAUX(IZ)
    ENDDO
  ENDDO
ELSE
  READ(15,*) ((ZRSM(J,JJ),J=1,NDATX),JJ=NDATY,1,-1)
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
INIV=0

CALL FAITOU(IREP,INUM,.TRUE.,CLNOMF,'OLD',.TRUE.,LLIMST,&
            &IMES,IARP,IARI,CLNOMC)
CALL CCHIEN(CLNOMC,INUM,IINF)

CLSUFF(-3)='PROP.URBANIS'
CLSUFF(-2)='PROP.TERRE  '
CLSUFF(-1)='IND.VEG.DOMI'
CLSUFF( 0)='IND.TERREMER'
CLSUFF( 1)='PROP.VEGETAT'
CLSUFF( 2)='Z0.FOIS.G   '
CLSUFF( 3)='ALBEDO      '

! Reload fields on C+I
DO J=-3,3
  CLPREF(J)='SURF    '
  CALL ELECI(IREP,INUM,CLPREF(J),INIV,CLSUFF(J),ZRES(1,J),NULOUT)
ENDDO
DO J=1,ITFING
  ZRES(J,0)=_ONE_-ZRES(J,0)
ENDDO

! Reload land-sea mask on C+I+E domain for EBICLI
CALL FACILE(IREP,INUM,CLPREF(0),INIV,CLSUFF(0),ZEXT(1,0),.FALSE.)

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
    IF ( LLNOVEG .OR. (ZZ0V(IX,IY) < ZEPX) ) THEN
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
    IF ( LLNOVEG .OR.(ZLAI(IX,IY) <= SMANQ) .OR. (ZRSM(IX,IY) < ZEPX) ) THEN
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
CALL EINTER8(ZFLD(1,1,1,1),IDATY,IDATX,IFLD,ZCMP(1,1,1),&
            &IYFING,IXFING,ITFING,EDELX,EDELY,NPINT,ICO,NULOUT)

!     3.3 Interpolation of fields, each with its own mask

IFLD=1
DO JF=1,JPNVAR

!  Intersection between mask and domain
  IMSKR=0
  IMSKI=0
  DO J=1,ITFING
    IF (ZCMP(J,JF,1) > _ZERO_) IMSKR=IMSKR+1
    IF (ZCMP(J,JF,1) > _ONE_-ZEPS) IMSKI=IMSKI+1
  ENDDO

!  No mask over the ALADIN domain : interpolation of data without mask
  IF (IMSKR == 0) THEN
    WRITE(NULOUT,'('' NO EFFECTIVE MASK - FIELD'',I2)') JF
    CALL EINTER8(ZFLD(1,1,JF,2),IDATY,IDATX,IFLD,ZCMP(1,JF,2),&
                &IYFING,IXFING,ITFING,EDELX,EDELY,NPINT,ICO,NULOUT)

!  No available data over the ALADIN domain
  ELSEIF (IMSKI == ITFING) THEN
    WRITE(NULOUT,'('' NO AVAILABLE DATA FOR THIS AREA !'',I2)') JF
    DO J=1,ITFING
      ZCMP(J,JF,2)= ZDEF(JF)
      ZCMS(J,JF,2)= ZDEF(JF)
    ENDDO

!  Standard case : interpolation of data with a mask
  ELSE
    CALL EINTER10(ZFLD(1,1,JF,2),IDATY,IDATX,IFLD,ZCMP(1,JF,2),&
                 &ZCMS(1,JF,2),IYFING,IXFING,ITFING,EDELX,EDELY,&
                 &NPINT,ICO,NULOUT,ZFLD(1,1,JF,1),&
                 &ZCMP(1,JF,1),ZRES(1,0),ZCMS(1,JF,1),SMASK)
  ENDIF
ENDDO

!     3.4 Modification (1-3) or creation (4-6) of ARPEGE fields

DO J=1,ITFING

!  First define initial value

!  Vegetation fraction
  IF (ZCMP(J,1,2) <= SMANQ) THEN
    ZV= ZCMS(J,1,2)
  ELSE
    ZV= ZCMP(J,1,2)
  ENDIF
  ZVI= MAX(_ZERO_,MIN(_ONE_,ZV))
  ZV= MIN(ZRES(J,1),ZVI*ZRES(J,-2))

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
  ZR= ZL/MAX(ZR,ZEPX)

!  Then correct according to land-use type

!  Set values over sea (no vegetation, albedo and roughness unchanged)
  IV= NINT(ZRES(J,-1))
  IF (IV == NTPMER) THEN
    ZRES(J,1)= _ZERO_
    ZRES(J,4)= _ZERO_
    ZRES(J,5)= SRSMX
    ZRES(J,6)= ZRES(J,2)
    ZRES(J,7)= _ZERO_
    ZRES(J,8)= ZRES(J,3)
  ELSE

!  Correct if vegetation cover is not significant
    IF ((IV == NTPGLA).OR.(ZVI < SVEG)) THEN
      ZV = _ZERO_
      Z0V= SZZ0D
      ZA = SALBD
      ZL = _ZERO_
      ZR = SRSMD
    ENDIF

!  Roughness length :
!  contributions from vegetation, urban areas and desert ; scaling
    ZU = ZRES(J,-3)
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

!     4. BIPER + WRITING FIELDS IN CLIM FILE
!     --------------------------------------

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

DO JC=1,JPNVAR+3
  DO J=1,ITFING
    ZEXT(J,JC)=ZRES(J,JC)
  ENDDO
ENDDO

IFLD=JPNVAR+4
CALL EBICLI(IFLD,INIVL,CLPREF(0),CLSUFF(0),INUM,ZEXT,LLBIP,LLWRI)

CALL ECHK923(INUM)

CALL LFILAF(IREP,INUM,.TRUE.)
CALL FAIRME(IREP,INUM,'KEEP')

!     ------------------------------------------------------------------

RETURN
END SUBROUTINE EINCLI4
