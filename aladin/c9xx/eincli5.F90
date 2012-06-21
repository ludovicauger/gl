SUBROUTINE EINCLI5


#include "tsmbkind.h"

USE YOMGEM   , ONLY : NSTAGP
USE YOMCLI   , ONLY : LIEEE    ,NDATX    ,NDATY    ,NTPMER   ,&
           &NTPGLA   ,NTPLAC   ,NPINT    ,ELONSW   ,ELATSW   ,&
           &EDLON    ,EDLAT    ,SMASK    ,SMANQ    ,SVEG     ,&
           &SFCZ0    ,STHER    ,SALBN    ,SALBX    ,SALBG    ,&
           &SEMIN    ,SEMIX    ,SEMIG    ,SDEPN    ,SDEPX    ,&
           &SARGN    ,SARGX    ,SSABN    ,SSABX    ,SRSMN    ,&
           &SRSMX    ,SZZ0U    ,SZZ0D    ,SZZ0N
USE YOMCST   , ONLY : RPI      ,RG
USE YOMDIM   , ONLY : NDGL     ,NDLON    ,NDGUN    ,NDGUX    ,NDLUN    ,NDLUX
USE YOMGC    , ONLY : GELAM    ,GELAT
USE YOMLUN   , ONLY : NULOUT   ,NULERR
USE YOMCT0   , ONLY : LMESSP

#ifdef DOC
!**** *EINCLI5*

!     PURPOSE
!     -------
!     This routine modifies climatological fields describing land surface
!     on a limited rectangular domain of the globe, in 1 climatological file.
!     Any of the fields computed in EINCLI2 and EINCLI4 may be changed, if
!     the corresponding high resolution data are available. Fields derived
!     in EINCLI1 (i.e. related to topography) or EINCLI3 cannot.

!**   INTERFACE
!     ---------

!     CALL EINCLI5

!     METHOD
!     ------
!     This routine modifies up to 17 fields wich characterize vegetation and
!     soil :
!      - percentage of vegetation
!      - max. percentage of vegetation
!      - land use type
!      - leaf area index
!      - minimum surface resistance of vegetation
!      - useful soil depth
!      - bare ground albedo
!      - albedo
!      - albedo of vegetation
!      - emissivity
!      - roughness length (cinetic + thermal)
!      - percentage of clay
!      - percentage of sand
!      - maximum soil depth
!     The target grid is a regular grid (geographical or in plane projection)
!     with possible rotation of the pole.
!     The source grid can be any regular rectangular latitude by longitude
!     grid, the first point being at the NW edge, longitudes going eastwards,
!     and latitude going southwards (the NE edge is before the SW edge).
!     The earth is supposed to be flat, i.e. the periodicity of the longitudes
!     as well as the symmetry of the latitudes is ignored; this program can be
!     used for a global source grid (although it has not been designed for
!     this task), but the interpolation at the boundaries will not be optimal.
!     Inside the input domain, the variables are averaged in a rectangular
!     latitude x longitude box around each point of the target grid; the size
!     of the box is approximately twice the distance between two points in the
!     target grid.
!     The missing data have a negative value, and it is assumed that the
!     location of missing data is the same for each field. Outside the domain
!     and over parts where data are missing, the original value is kept. At
!     the boundaries of the domain, a linear combination of the old and new
!     values is performed. Values are not modified if the corresponding file
!     is not available.
!     Input data are units 10 to 23 :
!     -mask describing missing data    (unit 10,file msk_HR)
!       -9999. -> missing  1. -> available
!     -bare ground albedo              (unit 11,file als_HR)
!     -emissivity                      (unit 12,file emi_HR)
!     -percentage of clay              (unit 13,file arg_HR)
!     -percentage of sand              (unit 14,file sab_HR)
!     -maximum soil depth              (unit 15,file dps_HR)
!     -dominant land use type          (unit 16,file itp_HR)
!     -maximum vegetation cover        (unit 17,file vgx_HR)
!     -current vegetation cover        (unit 18,file veg_HR)
!     -leaf area index                 (unit 19,file lai_HR)
!     -miminum surface resistance      (unit 20,file rsm_HR)
!     -roughness length of vegetation  (unit 21,file z0v_HR)
!     -albedo of vegetation            (unit 22,file alv_HR)
!     -root depth                      (unit 23,file dpr_HR)
!     Coherence between fields computed in EINCLI1,EINCLI2,EINCLI3 and EINCLI4
!     could be checked (not yet).
!     The output fields are added to or modified in the ARPEGE file.

!     EXTERNALS
!     ---------
!     ABOR1
!     CCHIEN
!     ELECI
!     EBICLI (previously EBIEN)
!     ECHK923
!     FA-LFI package (FAITOU,LFILAF,FACILE,FAIRME)

!     AUTHORS
!     -------

!     L. Gerard 3/06/1997 from INCLI5 and EINCLIC

!     MODIFICATIONS
!     -------------
!     D. Giard 97-10-16 roughness length of vegetation as output
!              97-12-08 maximum soil depth
!              97-12-12 call to ECHK923
!     P. Le Moigne 98-04-24 : calling sequence to FAIENC.
!     P. Le Moigne 98-05-14 : new way of reading binary data.
!     D. Iorgulescu 98-10-07 : EBICLI replace EBIEN, the fields are passed to
!                     the new EBICLI subroutine for biperiodicisation & writing
!     D. Giard 99-12-15 control of smoothing using NPINT
!     D. Giard 99-12-21 more surface types allowed
!     D. Giard 00-09-15 message passing
!     D. Giard 00-09-26 combining log(z0*) instead of z0*; z0v interpolated
!                       albedo of vegetation saved in clim file
!                       adjusting urbanisation to vegetation in part 2
!     D. Giard 00-10-20 new name for bare-ground albedo (both names kept)

#endif

IMPLICIT NONE

!------------------------------------------------------------------------
! Additional Parameters:
!------------------------------------------------------------------------

!     LOCAL INTEGER PARAMETERS
INTEGER_M :: JPTYVE


!     LOCAL REAL PARAMETERS
REAL_B :: PONDER

PARAMETER (PONDER=.25_JPRB,JPTYVE=5)

!------------------------------------------------------------------------
! INCLUDES
!------------------------------------------------------------------------

!------------------------------------------------------------------------
! LOCALS
!------------------------------------------------------------------------
! Input grid arrays:
REAL_B :: ZALS0(NDATX,NDATY),ZALV0(NDATX,NDATY),ZARG0(NDATX,NDATY)&
    &,ZDPR0(NDATX,NDATY),ZDPS0(NDATX,NDATY),ZEMI0(NDATX,NDATY)&
    &,ZITP0(NDATX,NDATY),ZLAI0(NDATX,NDATY),ZMSK0(NDATX,NDATY)&
    &,ZRSM0(NDATX,NDATY),ZSAB0(NDATX,NDATY),ZVEG0(NDATX,NDATY)&
    &,ZVGX0(NDATX,NDATY),ZZ0V0(NDATX,NDATY)
REAL_B ,ALLOCATABLE :: ZAUX1(:), ZAUX2(:)
! Output grid arrays (C+I):
REAL_B :: ZALB1((NDGUX-NDGUN+1)*(NDLUX-NDLUN+1))&
    &,ZALS1((NDGUX-NDGUN+1)*(NDLUX-NDLUN+1))&
    &,ZALV1((NDGUX-NDGUN+1)*(NDLUX-NDLUN+1))&
    &,ZARG1((NDGUX-NDGUN+1)*(NDLUX-NDLUN+1))&
    &,ZDEP1((NDGUX-NDGUN+1)*(NDLUX-NDLUN+1))&
    &,ZDPS1((NDGUX-NDGUN+1)*(NDLUX-NDLUN+1))&
    &,ZEMI1((NDGUX-NDGUN+1)*(NDLUX-NDLUN+1))&
    &,ZGZ01((NDGUX-NDGUN+1)*(NDLUX-NDLUN+1))&
    &,ZGZR1((NDGUX-NDGUN+1)*(NDLUX-NDLUN+1))&
    &,ZGZV1((NDGUX-NDGUN+1)*(NDLUX-NDLUN+1))&
    &,ZGZT1((NDGUX-NDGUN+1)*(NDLUX-NDLUN+1))&
    &,ZITM1((NDGUX-NDGUN+1)*(NDLUX-NDLUN+1))&
    &,ZITP1((NDGUX-NDGUN+1)*(NDLUX-NDLUN+1))&
    &,ZLAI1((NDGUX-NDGUN+1)*(NDLUX-NDLUN+1))&
    &,ZLND1((NDGUX-NDGUN+1)*(NDLUX-NDLUN+1))&
    &,ZRSM1((NDGUX-NDGUN+1)*(NDLUX-NDLUN+1))&
    &,ZSAB1((NDGUX-NDGUN+1)*(NDLUX-NDLUN+1))&
    &,ZURB1((NDGUX-NDGUN+1)*(NDLUX-NDLUN+1))&
    &,ZVEG1((NDGUX-NDGUN+1)*(NDLUX-NDLUN+1))&
    &,ZVGX1((NDGUX-NDGUN+1)*(NDLUX-NDLUN+1))
! Writing arrays (C+I+E)
REAL_B :: ZEXT(NDGL*NDLON,0:18)
REAL_B :: ZITP(JPTYVE)

CHARACTER CLFORM*12,CLNOMC*16,CLNOMF*10
CHARACTER CLPREF(0:18)*8,CLSUFF(0:18)*12
LOGICAL LLBIP(0:18),LLWRI(0:18)
INTEGER_M :: INIVL(0:18)

!     LOCAL INTEGER SCALARS
INTEGER_M :: I, I1LA, I1LO, I2LA, I2LO, IALS, IALV, IARG,&
             &IARI, IARP, IC, ID, IDLA, IDLO, IDPR, IDPS, IEMI, &
             &IFLD, IINF, IITP, ILAI, ILAT, ILON, IM, IMES, &
             &INDEX1, INDEX2, INIV, INUM, IOS, IPTL, IREP, &
             &IRSM, ISAB, IT, ITFING, IVEG, IVGX, IXFING, &
             &IYFING, IZ, IZ0V, J, JC, JJ, JLA, JLO, JT, JX, JY

!     LOCAL LOGICAL SCALARS
LOGICAL :: LLALS, LLALV, LLARG, LLCOSP, LLDPR, LLDPS,&
           &LLEMI, LLIMST, LLITP, LLLAI, LLMSK, LLOPEN, &
           &LLRSM, LLSAB, LLVEG, LLVEGC, LLVGX, LLZ0V

!     LOCAL REAL SCALARS
REAL_B :: ZALS, ZALV, ZALVO, ZARG, ZCV, ZD, ZDLA, ZDLO,&
          &ZDPR, ZDPRO, ZDPS, ZEMI, ZEPS, ZFZ0, ZITPM, &
          &ZITPN, ZLAI, ZLAT, ZLISSE, ZLON, ZLSR, ZMSK, ZPTL, &
          &ZRSM, ZSAB, ZSUM, ZURBO, ZVEG, ZVEGO, ZVGX, ZVGXO, &
          &ZW1, ZW2, ZZ0D, ZZ0U, ZZ0V, ZZ0VO, ZZARG, ZZDL, ZZSAB


!------------------------------------------------------------------------

!     1. SET INITIAL VALUES.
!        -------------------

!     1.1 Miscellaneous


! Final grid geometry:

IXFING=NDLUX-NDLUN+1
IYFING=NDGUX-NDGUN+1
ITFING=IXFING*IYFING

ZCV= 180._JPRB/RPI
ZEPS= 1.E-10_JPRB
ZFZ0= SFCZ0*RG
ZZ0U= LOG(SZZ0U)
ZZ0D= LOG(SZZ0D)
ZLISSE= _ONE_/REAL(NPINT,JPRB)

IF (LMESSP) THEN
  ID= 1
ELSE
  ID= 0
ENDIF

!     1.2 Type of data files

IF (LIEEE) THEN
  CLFORM='UNFORMATTED'
ELSE
  CLFORM='FORMATTED'
ENDIF

!     1.3 Missing data

!  Default is missing data
LLMSK=.FALSE.
LLALS=.FALSE.
LLEMI=.FALSE.
LLARG=.FALSE.
LLSAB=.FALSE.
LLDPS=.FALSE.
LLITP=.FALSE.
LLVGX=.FALSE.
LLVEG=.FALSE.
LLLAI=.FALSE.
LLRSM=.FALSE.
LLZ0V=.FALSE.
LLALV=.FALSE.
LLDPR=.FALSE.
IALS= 0
IEMI= 0
IARG= 0
ISAB= 0
IDPS= 0
IITP= 0
IVGX= 0
IVEG= 0
ILAI= 0
IRSM= 0
IZ0V= 0
IALV= 0
IDPR= 0
DO JJ=1,NDATY
  DO J=1,NDATX
    ZMSK0(J,JJ)= SMANQ - _ONE_
    ZALS0(J,JJ)= SMANQ - _ONE_
    ZEMI0(J,JJ)= SMANQ - _ONE_
    ZARG0(J,JJ)= SMANQ - _ONE_
    ZSAB0(J,JJ)= SMANQ - _ONE_
    ZDPS0(J,JJ)= SMANQ - _ONE_
    ZITP0(J,JJ)= SMANQ - _ONE_
    ZVGX0(J,JJ)= SMANQ - _ONE_
    ZVEG0(J,JJ)= SMANQ - _ONE_
    ZLAI0(J,JJ)= SMANQ - _ONE_
    ZRSM0(J,JJ)= SMANQ - _ONE_
    ZZ0V0(J,JJ)= SMANQ - _ONE_
    ZALV0(J,JJ)= SMANQ - _ONE_
    ZDPR0(J,JJ)= SMANQ - _ONE_
  ENDDO
ENDDO

!     1.4 Final biperiodization and writing

DO J=0,18
  LLBIP(J)=.TRUE.
  LLWRI(J)=.TRUE.
  INIVL(J)=0
ENDDO
LLBIP(0)=.FALSE.
LLBIP(1)=.FALSE.
LLWRI(0)=.FALSE.

DO JC=0,18
  DO J=1,NDGL*NDLON
    ZEXT(J,JC)=_ZERO_
  ENDDO
ENDDO

DO J=0,18
  CLPREF(J)='SURF'
ENDDO
CLSUFF( 0)='IND.TERREMER'
CLSUFF( 1)='IND.VEG.DOMI'
CLSUFF( 2)='PROP.VEGETAT'
CLSUFF( 3)='PROP.VEG.MAX'
CLSUFF( 4)='IND.FOLIAIRE'
CLSUFF( 5)='RESI.STO.MIN'
CLSUFF( 6)='EPAIS.SOL   '
CLSUFF( 7)='Z0.FOIS.G   '
CLSUFF( 8)='Z0VEG.FOIS.G'
CLSUFF( 9)='GZ0.THERM   '
CLSUFF(10)='ALBEDO      '
CLSUFF(11)='ALBEDO.SOLNU'
CLSUFF(12)='EMISSIVITE  '
CLSUFF(13)='PROP.ARGILE '
CLSUFF(14)='PROP.SABLE  '
CLSUFF(15)='EPAI.SOL.MAX'
CLSUFF(16)='ALBEDO.VEG  '
CLSUFF(17)='PROP.URBANIS'
CLSUFF(18)='ALBEDO.COMPL'

!     ------------------------------------------------------------------

!     2. CHECK AND READ DATASETS.
!        ------------------------

!     2.1 Check which files are available

!  Common mask
LLOPEN=.FALSE.
IOS= 0
INQUIRE(FILE='msk_HR',IOSTAT=IOS,EXIST=LLMSK,OPENED=LLOPEN)
LLMSK= LLMSK .AND. (IOS == 0) .AND. .NOT.LLOPEN
IF (.NOT.LLMSK) THEN
  WRITE(NULERR,'('' ERROR IN EINCLI5 :'',&
   &'' THE COMMON MASK (DEFINING MISSING DATA) IS NOT GIVEN !'')')
  CALL ABOR1
ENDIF
!  Bare ground albedo
INQUIRE(FILE='als_HR',IOSTAT=IOS,EXIST=LLALS,OPENED=LLOPEN)
LLALS= LLALS .AND. (IOS == 0) .AND. .NOT.LLOPEN
!  Emissivity
INQUIRE(FILE='emi_HR',IOSTAT=IOS,EXIST=LLEMI,OPENED=LLOPEN)
LLEMI= LLEMI .AND. (IOS == 0) .AND. .NOT.LLOPEN
!  Soil texture : percentages of clay and sand
INQUIRE(FILE='arg_HR',IOSTAT=IOS,EXIST=LLARG,OPENED=LLOPEN)
LLARG= LLARG .AND. (IOS == 0) .AND. .NOT.LLOPEN
INQUIRE(FILE='sab_HR',IOSTAT=IOS,EXIST=LLSAB,OPENED=LLOPEN)
LLSAB= LLSAB .AND. (IOS == 0) .AND. .NOT.LLOPEN
!  Maximum soil depth
INQUIRE(FILE='dps_HR',IOSTAT=IOS,EXIST=LLDPS,OPENED=LLOPEN)
LLDPS= LLDPS .AND. (IOS == 0) .AND. .NOT.LLOPEN
!  Land use type
INQUIRE(FILE='itp_HR',IOSTAT=IOS,EXIST=LLITP,OPENED=LLOPEN)
LLITP= LLITP .AND. (IOS == 0) .AND. .NOT.LLOPEN
!  Maximum and current vegetation cover
INQUIRE(FILE='vgx_HR',IOSTAT=IOS,EXIST=LLVGX,OPENED=LLOPEN)
LLVGX= LLVGX .AND. (IOS == 0) .AND. .NOT.LLOPEN
INQUIRE(FILE='veg_HR',IOSTAT=IOS,EXIST=LLVEG,OPENED=LLOPEN)
LLVEG= LLVEG .AND. (IOS == 0) .AND. .NOT.LLOPEN
!  Leaf area index and miminum surface resistance
INQUIRE(FILE='lai_HR',IOSTAT=IOS,EXIST=LLLAI,OPENED=LLOPEN)
LLLAI= LLLAI .AND. (IOS == 0) .AND. .NOT.LLOPEN
INQUIRE(FILE='rsm_HR',IOSTAT=IOS,EXIST=LLRSM,OPENED=LLOPEN)
LLRSM= LLRSM .AND. (IOS == 0) .AND. .NOT.LLOPEN
!  Roughness length of vegetation
INQUIRE(FILE='z0v_HR',IOSTAT=IOS,EXIST=LLZ0V,OPENED=LLOPEN)
LLZ0V= LLZ0V .AND. (IOS == 0) .AND. .NOT.LLOPEN
!  Albedo of vegetation
INQUIRE(FILE='alv_HR',IOSTAT=IOS,EXIST=LLALV,OPENED=LLOPEN)
LLALV= LLALV .AND. (IOS == 0) .AND. .NOT.LLOPEN
!  Root depth
INQUIRE(FILE='dpr_HR',IOSTAT=IOS,EXIST=LLDPR,OPENED=LLOPEN)
LLDPR= LLDPR .AND. (IOS == 0) .AND. .NOT.LLOPEN

!     2.2 Check which fields will be modified

IF (.NOT. (LLARG.AND.LLSAB)) THEN
  LLARG= .FALSE.
  LLSAB= .FALSE.
ENDIF
IF (.NOT. (LLVEG.AND.LLVGX)) THEN
  LLVEG= .FALSE.
  LLVGX= .FALSE.
ENDIF
IF (.NOT. (LLLAI.AND.LLRSM)) THEN
  LLLAI= .FALSE.
  LLRSM= .FALSE.
ENDIF

LLVEGC=LLLAI.AND.LLZ0V.AND.LLALV.AND.LLDPR.AND.LLEMI
IF (LLVEG .AND. .NOT. LLVEGC) THEN
  WRITE(NULERR,'('' CAUTION :'',&
   &'' IF VEGETATION FRACTION IS MODIFIED BY EINCLI5,'',&
   &'' ALL VEGETATION CHARACTERISTICS SHOULD BE MODIFIED !'')')
ENDIF
IF (LLITP .AND. .NOT. LLVEGC) THEN
  WRITE(NULERR,'('' CAUTION :'',&
   &'' IF LAND USE TYPE IS MODIFIED BY EINCLI5,'',&
   &'' ALL VEGETATION CHARACTERISTICS SHOULD BE MODIFIED !'')')
ENDIF

IF ((LLDPS.OR.LLDPR).AND..NOT.LLARG) THEN
  WRITE(NULERR,'('' CAUTION :'',&
   &'' SOIL DEPTH MODIFIED BY EINCLI5 BUT NOT SOIL TEXTURE'')')
ENDIF
IF (LLARG.AND..NOT.(LLDPS.OR.LLDPR)) THEN
  WRITE(NULERR,'('' CAUTION :'',&
   &'' SOIL TEXTURE MODIFIED BY EINCLI5 BUT NOT SOIL DEPTH'')')
ENDIF

IF (LLVEG.AND..NOT.LLITP) WRITE(NULERR,'('' CAUTION :'',&
  &'' VEGET. COVER MODIFIED BY EINCLI5 BUT NOT VEGETATION TYPE'')')
IF (LLLAI.AND..NOT.LLITP) WRITE(NULERR,'('' CAUTION :'',&
  &'' LAI, RSMIN MODIFIED BY EINCLI5 BUT NOT VEGETATION TYPE'')')
IF (LLZ0V.AND..NOT.LLITP) WRITE(NULERR,'('' CAUTION :'',&
  &'' Z0 OF VEGET. MODIFIED BY EINCLI5 BUT NOT VEGETATION TYPE'')')
IF (LLALV.AND..NOT.LLITP) WRITE(NULERR,'('' CAUTION :'',&
  &'' VEG. ALBEDO MODIFIED BY EINCLI5 BUT NOT VEGETATION TYPE'')')
IF (LLDPR.AND..NOT.LLITP) WRITE(NULERR,'('' CAUTION :'',&
  &'' ROOT DEPTH MODIFIED BY EINCLI5 BUT NOT VEGETATION TYPE'')')

IF (.NOT.(LLALS.OR.LLEMI.OR.LLARG.OR.LLDPS.OR.LLITP.OR.&
         &LLVEG.OR.LLLAI.OR.LLZ0V.OR.LLALV.OR.LLDPR))&
  &CALL ABOR1('ERROR IN EINCLI5 : NO FIELDS TO MODIFY !')

!     2.3 Read and check the mask (missing)

IF (LIEEE) THEN
  ALLOCATE (ZAUX1(NDATX*NDATY))
  IF (LLARG.OR.LLVEG.OR.LLLAI) THEN
    ALLOCATE (ZAUX2(NDATX*NDATY))
  ENDIF
ENDIF

OPEN(UNIT=10,FILE='msk_HR',FORM=CLFORM)
IF (LIEEE) THEN
  READ(10)ZAUX1
  DO JJ=NDATY,1,-1
    DO J=1,NDATX
      IZ=J+(NDATY-JJ)*NDATX
      ZMSK0(J,JJ)=ZAUX1(IZ)
    ENDDO
  ENDDO
ELSE
  READ(10,*) ((ZMSK0(J,JJ),J=1,NDATX),JJ=NDATY,1,-1)
ENDIF
CLOSE(10)
DO JJ=1,NDATY
  DO J=1,NDATX
    IF ((ZMSK0(J,JJ) > SMANQ) .AND. (ABS(ZMSK0(J,JJ)-_ONE_) > ZEPS))&
     &CALL ABOR1(' ERROR IN EINCLI5 : UNEXPECTED MASK VALUE !')
  ENDDO
ENDDO

!     2.4 Read new data

!  Bare ground albedo
IF (LLALS) THEN
  OPEN(UNIT=11,FILE='als_HR',FORM=CLFORM)
  IF (LIEEE) THEN
    READ(11)ZAUX1
    DO JJ=NDATY,1,-1
      DO J=1,NDATX
        IZ=J+(NDATY-JJ)*NDATX
        ZALS0(J,JJ)=ZAUX1(IZ)
      ENDDO
    ENDDO
  ELSE
    READ(11,*) ((ZALS0(J,JJ),J=1,NDATX),JJ=NDATY,1,-1)
  ENDIF
  CLOSE(11)
  IALS= 1
ENDIF
!  Emissivity
IF (LLEMI) THEN
  OPEN(UNIT=12,FILE='emi_HR',FORM=CLFORM)
  IF (LIEEE) THEN
    READ(12)ZAUX1
    DO JJ=NDATY,1,-1
      DO J=1,NDATX
        IZ=J+(NDATY-JJ)*NDATX
        ZEMI0(J,JJ)=ZAUX1(IZ)
      ENDDO
    ENDDO
  ELSE
    READ(12,*) ((ZEMI0(J,JJ),J=1,NDATX),JJ=NDATY,1,-1)
  ENDIF
  CLOSE(12)
  IEMI= 1
ENDIF
!  Soil texture : percentages of clay and sand
IF (LLARG) THEN
  OPEN(UNIT=13,FILE='arg_HR',FORM=CLFORM)
  OPEN(UNIT=14,FILE='sab_HR',FORM=CLFORM)
  IF (LIEEE) THEN
    READ(13)ZAUX1
    READ(14)ZAUX2
    DO JJ=NDATY,1,-1
      DO J=1,NDATX
        IZ=J+(NDATY-JJ)*NDATX
        ZARG0(J,JJ)=ZAUX1(IZ)
        ZSAB0(J,JJ)=ZAUX2(IZ)
      ENDDO
    ENDDO
  ELSE
    READ(13,*) ((ZARG0(J,JJ),J=1,NDATX),JJ=NDATY,1,-1)
    READ(14,*) ((ZSAB0(J,JJ),J=1,NDATX),JJ=NDATY,1,-1)
  ENDIF
  CLOSE(13)
  CLOSE(14)
  IARG= 1
  ISAB= 1
ENDIF
!  Maximum soil depth
IF (LLDPS) THEN
  OPEN(UNIT=15,FILE='dps_HR',FORM=CLFORM)
  IF (LIEEE) THEN
    READ(15)ZAUX1
    DO JJ=NDATY,1,-1
      DO J=1,NDATX
        IZ=J+(NDATY-JJ)*NDATX
        ZDPS0(J,JJ)=ZAUX1(IZ)
      ENDDO
    ENDDO
  ELSE
    READ(15,*) ((ZDPS0(J,JJ),J=1,NDATX),JJ=NDATY,1,-1)
  ENDIF
  CLOSE(15)
  IDPS= 1
ENDIF
!  Land use type
IF (LLITP) THEN
  OPEN(UNIT=16,FILE='itp_HR',FORM=CLFORM)
  IF (LIEEE) THEN
    READ(16)ZAUX1
    DO JJ=NDATY,1,-1
      DO J=1,NDATX
        IZ=J+(NDATY-JJ)*NDATX
        ZITP0(J,JJ)=ZAUX1(IZ)
      ENDDO
    ENDDO
  ELSE
    READ(16,*) ((ZITP0(J,JJ),J=1,NDATX),JJ=NDATY,1,-1)
  ENDIF
  CLOSE(16)
  IITP= 1
ENDIF
!  Maximum and current vegetation cover
IF (LLVEG) THEN
  OPEN(UNIT=17,FILE='vgx_HR',FORM=CLFORM)
  OPEN(UNIT=18,FILE='veg_HR',FORM=CLFORM)
  IF (LIEEE) THEN
    READ(17)ZAUX1
    READ(18)ZAUX2
    DO JJ=NDATY,1,-1
      DO J=1,NDATX
        IZ=J+(NDATY-JJ)*NDATX
        ZVGX0(J,JJ)=ZAUX1(IZ)
        ZVEG0(J,JJ)=ZAUX2(IZ)
      ENDDO
    ENDDO
  ELSE
    READ(17,*) ((ZVGX0(J,JJ),J=1,NDATX),JJ=NDATY,1,-1)
    READ(18,*) ((ZVEG0(J,JJ),J=1,NDATX),JJ=NDATY,1,-1)
  ENDIF
  CLOSE(17)
  CLOSE(18)
  IVGX= 1
  IVEG= 1
ENDIF
!  Leaf area index and miminum surface resistance
IF (LLLAI) THEN
  OPEN(UNIT=19,FILE='lai_HR',FORM=CLFORM)
  OPEN(UNIT=20,FILE='rsm_HR',FORM=CLFORM)
  IF (LIEEE) THEN
    READ(19)ZAUX1
    READ(20)ZAUX2
    DO JJ=NDATY,1,-1
      DO J=1,NDATX
        IZ=J+(NDATY-JJ)*NDATX
        ZLAI0(J,JJ)=ZAUX1(IZ)
        ZRSM0(J,JJ)=ZAUX2(IZ)
      ENDDO
    ENDDO
  ELSE
    READ(19,*) ((ZLAI0(J,JJ),J=1,NDATX),JJ=NDATY,1,-1)
    READ(20,*) ((ZRSM0(J,JJ),J=1,NDATX),JJ=NDATY,1,-1)
  ENDIF
  CLOSE(19)
  CLOSE(20)
  ILAI= 1
  IRSM= 1
ENDIF
!  Roughness length of vegetation
IF (LLZ0V) THEN
  OPEN(UNIT=21,FILE='z0v_HR',FORM=CLFORM)
  IF (LIEEE) THEN
    READ(21)ZAUX1
    DO JJ=NDATY,1,-1
      DO J=1,NDATX
        IZ=J+(NDATY-JJ)*NDATX
        ZZ0V0(J,JJ)=ZAUX1(IZ)
      ENDDO
    ENDDO
  ELSE
    READ(21,*) ((ZZ0V0(J,JJ),J=1,NDATX),JJ=NDATY,1,-1)
  ENDIF
  CLOSE(21)
  IZ0V= 1
ENDIF
!  Albedo of vegetation
IF (LLALV) THEN
  OPEN(UNIT=22,FILE='alv_HR',FORM=CLFORM)
  IF (LIEEE) THEN
    READ(22)ZAUX1
    DO JJ=NDATY,1,-1
      DO J=1,NDATX
        IZ=J+(NDATY-JJ)*NDATX
        ZALV0(J,JJ)=ZAUX1(IZ)
      ENDDO
    ENDDO
  ELSE
    READ(22,*) ((ZALV0(J,JJ),J=1,NDATX),JJ=NDATY,1,-1)
  ENDIF
  CLOSE(22)
  IALV= 1
ENDIF
!  Root depth
IF (LLDPR) THEN
  OPEN(UNIT=23,FILE='dpr_HR',FORM=CLFORM)
  IF (LIEEE) THEN
    READ(23)ZAUX1
    DO JJ=NDATY,1,-1
      DO J=1,NDATX
        IZ=J+(NDATY-JJ)*NDATX
        ZDPR0(J,JJ)=ZAUX1(IZ)
      ENDDO
    ENDDO
  ELSE
    READ(23,*) ((ZDPR0(J,JJ),J=1,NDATX),JJ=NDATY,1,-1)
  ENDIF
  CLOSE(23)
  IDPR= 1
ENDIF

!  Deallocate temporary space
IF (LIEEE) THEN
  DEALLOCATE (ZAUX1)
  IF (LLARG.OR.LLVEG.OR.LLLAI) THEN
    DEALLOCATE (ZAUX2)
  ENDIF
ENDIF

IC= IALS + IEMI + IARG + ISAB + IDPS + IITP + IVGX &
 &+ IVEG + ILAI + IRSM + IZ0V + IALV + IDPR

!     ------------------------------------------------------------------

!     3. READ ARPEGE FIELDS.
!        -------------------

INUM=3
IREP=0
IARI=0
IARP=31
IMES=1
CLNOMF='Const.Clim'
CLNOMC='Const.Clim.Surfa'
LLIMST=.TRUE.

IINF=-1
INIV=0
LLCOSP=.FALSE.

CALL FAITOU(IREP,INUM,.TRUE.,CLNOMF,'OLD',.TRUE.,LLIMST,&
           &IMES,IARP,IARI,CLNOMC)
CALL CCHIEN(CLNOMC,INUM,IINF)

CALL ELECI(IREP,INUM,'SURF',INIV,'IND.TERREMER',ZITM1,NULOUT)
CALL ELECI(IREP,INUM,'SURF',INIV,'PROP.TERRE  ',ZLND1,NULOUT)
CALL ELECI(IREP,INUM,'SURF',INIV,'PROP.URBANIS',ZURB1,NULOUT)
CALL ELECI(IREP,INUM,'SURF',INIV,'PROP.VEGETAT',ZVEG1,NULOUT)
CALL ELECI(IREP,INUM,'SURF',INIV,'PROP.VEG.MAX',ZVGX1,NULOUT)
CALL ELECI(IREP,INUM,'SURF',INIV,'IND.VEG.DOMI',ZITP1,NULOUT)
CALL ELECI(IREP,INUM,'SURF',INIV,'IND.FOLIAIRE',ZLAI1,NULOUT)
CALL ELECI(IREP,INUM,'SURF',INIV,'RESI.STO.MIN',ZRSM1,NULOUT)
CALL ELECI(IREP,INUM,'SURF',INIV,'EPAIS.SOL   ',ZDEP1,NULOUT)
CALL ELECI(IREP,INUM,'SURF',INIV,'Z0.FOIS.G   ',ZGZ01,NULOUT)
CALL ELECI(IREP,INUM,'SURF',INIV,'Z0REL.FOIS.G',ZGZR1,NULOUT)
CALL ELECI(IREP,INUM,'SURF',INIV,'Z0VEG.FOIS.G',ZGZV1,NULOUT)
CALL ELECI(IREP,INUM,'SURF',INIV,'GZ0.THERM   ',ZGZT1,NULOUT)
CALL ELECI(IREP,INUM,'SURF',INIV,'ALBEDO      ',ZALB1,NULOUT)
CALL ELECI(IREP,INUM,'SURF',INIV,'ALBEDO.SOLNU',ZALS1,NULOUT)
CALL ELECI(IREP,INUM,'SURF',INIV,'ALBEDO.VEG  ',ZALV1,NULOUT)
CALL ELECI(IREP,INUM,'SURF',INIV,'EMISSIVITE  ',ZEMI1,NULOUT)
CALL ELECI(IREP,INUM,'SURF',INIV,'PROP.ARGILE ',ZARG1,NULOUT)
CALL ELECI(IREP,INUM,'SURF',INIV,'PROP.SABLE  ',ZSAB1,NULOUT)
CALL ELECI(IREP,INUM,'SURF',INIV,'EPAI.SOL.MAX',ZDPS1,NULOUT)

CALL FACILE(IREP,INUM,CLPREF(0),INIV,CLSUFF(0),ZEXT(1,0),LLCOSP)

!     ------------------------------------------------------------------

!     4. LOOP ON THE ALADIN GRID.
!        ------------------------

! ALADIN GEOMETRY: zone C+I
!   NDGUN to NDGUX, NDLUN to NDLUX
!   I = index of the element in the final grid

I=0
IM=0
IT=0
DO JJ=1,IYFING
  DO J=1,IXFING
    I=I+1

!  Only land points are considered here :
    IF (ZITM1(I) <= SMASK) GO TO 410
    IT=IT+1

!  Check the position of the point relative to the dataset and define the
!  interpolation box if required. Only points inside the domain or close to
!  its boundary are considered here.
!   ILAT/ILON : latitude/longitude of the nearest point in the input grid
!   IDLA/IDLO : latitude/longitude radius of the box
!   I1LA/I2LA/I1LO/I2LO : north/south/west/east edges of the box
!  The size of the box inside which input data are considered and averaged 
!  is by default twice the model mesh-size if each direction. This can be 
!  reduced (to keep sharp gradients) by increasing the namelist variable 
!  NPINT (1 by default), i.e. decreasing ZLISSE.

!  Check the latitude
    ZLAT= GELAT(J+NSTAGP(JJ)-ID)*ZCV
    ILAT= NINT(_HALF_+(ZLAT-ELATSW)/EDLAT)
!  Latitude mesh size evaluation (including projected grids) (in degrees):
    IF (JJ < IYFING.AND.JJ > 1) THEN
      ZZDL= (GELAT(J+NSTAGP(JJ+1)-ID)-GELAT(J+NSTAGP(JJ-1)-ID))*ZCV&
           &/_TWO_
    ELSEIF(JJ < IYFING) THEN
      ZZDL= (GELAT(J+NSTAGP(JJ+1)-ID)-GELAT(J+NSTAGP(JJ  )-ID))*ZCV
    ELSE
      ZZDL= (GELAT(J+NSTAGP(JJ  )-ID)-GELAT(J+NSTAGP(JJ-1)-ID))*ZCV
    ENDIF
    ZDLA= ZLISSE*ZZDL/EDLAT
    IDLA= INT(ZDLA)
    IF (ILAT < (1-IDLA) .OR. ILAT > (NDATY+IDLA)) GO TO 410
    I1LA= MAX(1    ,ILAT-IDLA)
    I2LA= MIN(NDATY,ILAT+IDLA)
!  Check the longitude
    ZLON= GELAM(J+NSTAGP(JJ)-ID)*ZCV
    ZZDL=MOD(ZLON-ELONSW,360._JPRB)
    IF (ZZDL < 0) ZZDL=ZZDL+360._JPRB
    ILON= NINT(_HALF_+(ZZDL)/EDLON)

    IF (ILON <= _ZERO_.OR.ILON > NDATX) GOTO 410
!  Longitude mesh size evaluation (including projected grids) (in degrees):
    IF (J < IXFING.AND.J > 1) THEN
      ZZDL= (GELAM(J+1+NSTAGP(JJ)-ID)-GELAM(J-1+NSTAGP(JJ)-ID))*ZCV&
	        &/_TWO_
      IF (ZZDL < _ZERO_) ZZDL=ZZDL+180._JPRB
    ELSE
      IF(J < IXFING) THEN
        ZZDL= (GELAM(J+1+NSTAGP(JJ)-ID)-GELAM(  J+NSTAGP(JJ)-ID))*ZCV
      ELSE
        ZZDL= (GELAM(  J+NSTAGP(JJ)-ID)-GELAM(J-1+NSTAGP(JJ)-ID))*ZCV
      ENDIF
!  ZZDL MUST be >0:
      ZZDL=MOD(ZZDL,360._JPRB)
      IF (ZZDL < _ZERO_) ZZDL=ZZDL+360._JPRB
    ENDIF
    ZDLO= ZLISSE*ZZDL/EDLON
    IDLO= MIN(INT(ZDLO),NDATX/4)
    I1LO=MAX(ILON-IDLO,1)
    I2LO=MIN(ILON+IDLO,NDATX)

!  Initialize new fields
    ZMSK= _ZERO_
    ZALS= _ZERO_
    ZEMI= _ZERO_
    ZARG= _ZERO_
    ZSAB= _ZERO_
    ZDPS= _ZERO_
    ZVGX= _ZERO_
    ZVEG= _ZERO_
    ZLAI= _ZERO_
    ZLSR= _ZERO_
    ZZ0V= _ZERO_
    ZALV= _ZERO_
    ZDPR= _ZERO_
    DO JT=1,JPTYVE
      ZITP(JT)= _ZERO_
    ENDDO

!  Save previous fields
    ZVEGO= ZVEG1(I)
    ZVGXO= ZVGX1(I)
    ZURBO= ZURB1(I)
    ZZ0VO= ZGZV1(I)/ZFZ0
    ZALVO= ZALB1(I)
    ZDPRO= ZDEP1(I)
    IF (ZVEGO >= SVEG) THEN
      ZALVO= (ZALB1(I)-(_ONE_-ZVEGO)*ZALS1(I))/ZVEGO
      ZZ0VO= (LOG(ZZ0VO) - ZURBO*ZZ0U - (_ONE_-ZURBO-ZVEGO)*ZZ0D)/ZVEGO
      ZZ0VO= EXP(ZZ0VO)
    ENDIF
    IF (ZVGXO >= SVEG) THEN
      ZDPRO= (ZDEP1(I)-(_ONE_-ZVGXO)*ZDPS1(I))/ZVGXO
    ENDIF

!  Compute new values
    IPTL=0
    DO JLA=I1LA,I2LA
      DO JLO=I1LO,I2LO
!  Mask
        ZMSK= ZMSK + MAX(_ZERO_,ZMSK0(JLO,JLA))
!  Land use type
        DO JT=1,JPTYVE
          IF (NINT(ZITP0(JLO,JLA)) == JT) ZITP(JT)= ZITP(JT) + _ONE_
        ENDDO
!  Bare ground albedo, emissivity
        ZALS= ZALS + MAX(_ZERO_,ZALS0(JLO,JLA))
        ZEMI= ZEMI + MAX(_ZERO_,ZEMI0(JLO,JLA))
!  Soil texture and depth
        ZARG= ZARG + MAX(_ZERO_,ZARG0(JLO,JLA))
        ZSAB= ZSAB + MAX(_ZERO_,ZSAB0(JLO,JLA))
        ZDPS= ZDPS + MAX(_ZERO_,ZDPS0(JLO,JLA))
!  Vegetation cover
        ZVGX= ZVGX + MAX(_ZERO_,ZVGX0(JLO,JLA))
        ZVEG= ZVEG + MAX(_ZERO_,ZVEG0(JLO,JLA))
!  Leaf area index and minimum surface resistance
        ZLAI= ZLAI + MAX(_ZERO_,ZLAI0(JLO,JLA))
        IF (ZRSM0(JLO,JLA) > ZEPS) THEN
          ZLSR= ZLSR + MAX(_ZERO_,ZLAI0(JLO,JLA))/ZRSM0(JLO,JLA)
        ENDIF
!  Roughness length and albedo of vegetation
        ZZ0V= ZZ0V + MAX(_ZERO_,ZZ0V0(JLO,JLA))
        ZALV= ZALV + MAX(_ZERO_,ZALV0(JLO,JLA))
        ZDPR= ZDPR + MAX(_ZERO_,ZDPR0(JLO,JLA))
!  Number of points in the box:
        IPTL=IPTL+1
      ENDDO
    ENDDO
!  End of the two loops in the rectangular latitude x longitude box
!  ZMSK : Number of non-missing data in the box
!  ZPTL : Maximum number of land points in the box
!         (including the part of the box outside the domain)
    IF (ZMSK < ZEPS) GO TO 410
    IM=IM+1
!c This cannot work with the borders' cut
!c      ZPTL=REAL((2*IDLA+1)*(2*IDLO+1),KIND(ZPTL))*ZLND1(I)
    ZPTL=IPTL*ZLND1(I)
    ZPTL=MAX(ZMSK,ZPTL)

!  Compute new fields
!  Choice of the dominant type of vegetation. The dominant vegetation must
!  exceed 25% x, otherwise, the old type is kept.
    ZITPN= ZITP1(I)
    ZITPM= PONDER*ZPTL
    DO JT=1,JPTYVE
      IF ((JT /= NTPMER).AND.(JT /= NTPLAC).AND.(ZITP(JT) >= ZITPM)) THEN
        ZITPN= REAL(JT,JPRB)
        ZITPM= ZITP(JT)
      ENDIF
    ENDDO
    ZITP1(I)= ZITPN*IITP + ZITP1(I)*(1-IITP)
!  For the other parameters, a linear combination is done with the weights
!  ZW1 for the input data and ZW2 for the initial data, provided data are not
!  missing (Ixxx=1). Else (Ixxx=0), the previous value is kept.
    ZW1=_ONE_/ZPTL
    ZW2=_ONE_-ZMSK*ZW1
!  Bare ground albedo, emissivity
    ZALS1(I)= (ZW1*ZALS + ZW2*ZALS1(I))*IALS + ZALS1(I)*(1-IALS)
    ZEMI1(I)= (ZW1*ZEMI + ZW2*ZEMI1(I))*IEMI + ZEMI1(I)*(1-IEMI)
!  Soil texture and depth
    ZARG1(I)= (ZW1*ZARG + ZW2*ZARG1(I))*IARG + ZARG1(I)*(1-IARG)
    ZSAB1(I)= (ZW1*ZSAB + ZW2*ZSAB1(I))*ISAB + ZSAB1(I)*(1-ISAB)
    ZDPS1(I)= (ZW1*ZDPS + ZW2*ZDPS1(I))*IDPS + ZDPS1(I)*(1-IDPS)
!  Vegetation cover
    ZVGX= MAX(_ZERO_,MIN(ZMSK,ZVGX*ZLND1(I)))
    ZVEG= MAX(_ZERO_,MIN(ZVGX,ZVEG*ZLND1(I)))
    ZVGX1(I)= (ZW1*ZVGX + ZW2*ZVGX1(I))*IVGX + ZVGX1(I)*(1-IVGX)
    ZVEG1(I)= (ZW1*ZVEG + ZW2*ZVEG1(I))*IVEG + ZVEG1(I)*(1-IVEG)
    ZURB1(I)= MIN(_ONE_-ZVGX1(I),ZURB1(I))
!  Leaf area index and minimum surface resistance
    ZLSR= ZW1*ZLSR + ZW2*ZLAI1(I)/MAX(ZEPS,ZRSM1(I))
    ZLAI= MAX(_ZERO_,ZLAI)
    ZLAI1(I)= (ZW1*ZLAI + ZW2*ZLAI1(I))*ILAI + ZLAI1(I)*(1-ILAI)
    IF (ZLSR > ZEPS) THEN
      ZRSM= ZLAI1(I)/ZLSR
    ELSE
      ZRSM= SRSMX
    ENDIF
    ZRSM1(I)= ZRSM*IRSM + ZRSM1(I)*(1-IRSM)
!  Roughness lengths
    ZZ0V= (ZW1*ZZ0V + ZW2*ZZ0VO)*IZ0V + ZZ0VO*(1-IZ0V)
    ZZ0V= ZVEG1(I)*LOG(ZZ0V) + ZURB1(I)*ZZ0U +&
        & (_ONE_-ZURB1(I)-ZVEG1(I))*ZZ0D
    ZGZV1(I)= ZFZ0*EXP(ZZ0V)
    ZGZ01(I)= SQRT( ZGZR1(I)**2 + ZGZV1(I)**2 )
    ZGZT1(I)= ZGZ01(I)*STHER
!  Albedos (total, vegetation)
    ZALV1(I)= (ZW1*ZALV + ZW2*ZALVO)*IALV + ZALVO*(1-IALV)
    ZALB1(I)= ZVEG1(I)*ZALV1(I) + (_ONE_-ZVEG1(I))*ZALS1(I)
!  Useful soil depth
    ZDPR= (ZW1*ZDPR + ZW2*ZDPRO)*IDPR + ZDPRO*(1-IDPR)
    ZDEP1(I)= ZVGX1(I)*ZDPR + (_ONE_-ZVGX1(I))*ZDPS1(I)

! Corrections according to land use type
!  Ice
    IF (NINT(ZITP1(I)) == NTPGLA) THEN
      ZALS1(I)= SALBG
      ZEMI1(I)= SEMIG
      ZARG1(I)= SARGN
      ZSAB1(I)= SSABN
      ZDPS1(I)= SDEPN
      ZDEP1(I)= SDEPN
      ZVGX1(I)= _ZERO_
      ZVEG1(I)= _ZERO_
    ENDIF
!  Desert
    IF (ZVGX1(I) < SVEG*ZLND1(I)) THEN
      ZVGX1(I)= _ZERO_
      ZDEP1(I)= ZDPS1(I)
    ENDIF
    IF (ZVEG1(I) < SVEG*ZLND1(I)) THEN
      ZVEG1(I)= _ZERO_
      ZLAI1(I)= _ZERO_
      ZRSM1(I)= SRSMX
      ZALV1(I)= SALBN
      ZALB1(I)= ZALS1(I)
      ZGZV1(I)= ZFZ0*EXP(ZURB1(I)*ZZ0U + (_ONE_-ZURB1(I))*ZZ0D)
      ZGZ01(I)= SQRT( ZGZR1(I)**2 + ZGZV1(I)**2 )
      ZGZT1(I)= ZGZ01(I)*STHER
    ENDIF
!  Extrema
    ZALS1(I)= MIN(SALBX,MAX(SALBN,ZALS1(I)))
    ZALV1(I)= MIN(SALBX,MAX(SALBN,ZALV1(I)))
    ZALB1(I)= MIN(SALBX,MAX(SALBN,ZALB1(I)))
    ZEMI1(I)= MIN(SEMIX,MAX(SEMIN,ZEMI1(I)))
    ZDPS1(I)= MIN(SDEPX,MAX(SDEPN,ZDPS1(I)))
    ZDEP1(I)= MIN(SDEPX,MAX(SDEPN,ZDEP1(I)))
    ZRSM1(I)= MIN(SRSMX,MAX(SRSMN,ZRSM1(I)))
    ZGZV1(I)= MAX(SZZ0N*ZFZ0,ZGZV1(I))
    ZGZ01(I)= MAX(SZZ0N*ZFZ0,ZGZ01(I))
    ZGZT1(I)= MAX(SZZ0N*ZFZ0*STHER,ZGZT1(I))
    ZZARG= MIN(SARGX,MAX(SARGN,ZARG1(I)))
    ZZSAB= MIN(SSABX,MAX(SSABN,ZSAB1(I)))
    ZSUM=MAX(100._JPRB,ZZARG+ZZSAB)/100._JPRB
    ZARG1(I)= ZZARG/ZSUM
    ZSAB1(I)= ZZSAB/ZSUM

    410 CONTINUE
  ENDDO
ENDDO

IF (IM == 0) CALL ABOR1(' ERROR IN EINCLI5 : NO MODIFICATION !')
WRITE(NULOUT,'(I6,''/'',I6,'' POINTS MODIFIED BY EINCLI5'')')IM,IT
WRITE(NULOUT,'(I2,'' FIELDS MODIFIED BY EINCLI5'')') IC

!     ------------------------------------------------------------------

!     5. BIPER + WRITING THE CLIM FILE.
!        ------------------------------

! Special case for land-use type: no biperiodization
! Find out the Globally dominant type:
DO JT=1,JPTYVE
  ZITP(JT)=_ZERO_
ENDDO
DO JJ=1,ITFING
  IT=NINT(ZITP1(JJ))
  ZITP(IT)=ZITP(IT)+1
ENDDO
IT=0
ZD=_ZERO_
DO JT=1,JPTYVE
  IF (ZD < ZITP(JT))THEN
    IT=JT
    ZD=ZITP(JT)
  ENDIF
ENDDO
! Now use this type IT to fill the Extension zone
INDEX1=0
INDEX2=0
DO JY=1,IYFING
  DO JX=1,IXFING
    ZEXT(JX+INDEX2,1)=ZITP1(JX+INDEX1)
  ENDDO
  DO JX=IXFING+1,NDLON
    ZEXT(JX+INDEX2,1)=IT
  ENDDO
  INDEX1=INDEX1+IXFING
  INDEX2=INDEX2+NDLON
ENDDO
DO JY=IYFING+1,NDGL
  DO JX=1,NDLON
    ZEXT(JX+INDEX2,1)=IT
  ENDDO
  INDEX2=INDEX2+NDLON
ENDDO

! Biperiodization and storing for other fields:

DO J=1,ITFING
  ZEXT(J, 2)= ZVEG1(J)
  ZEXT(J, 3)= ZVGX1(J)
  ZEXT(J, 4)= ZLAI1(J)
  ZEXT(J, 5)= ZRSM1(J)
  ZEXT(J, 6)= ZDEP1(J)
  ZEXT(J, 7)= ZGZ01(J)
  ZEXT(J, 8)= ZGZV1(J)
  ZEXT(J, 9)= ZGZT1(J)
  ZEXT(J,10)= ZALB1(J)
  ZEXT(J,11)= ZALS1(J)
  ZEXT(J,12)= ZEMI1(J)
  ZEXT(J,13)= ZARG1(J)
  ZEXT(J,14)= ZSAB1(J)
  ZEXT(J,15)= ZDPS1(J)
  ZEXT(J,16)= ZALV1(J)
  ZEXT(J,17)= ZURB1(J)
  ZEXT(J,18)= ZALS1(J)
ENDDO
IFLD=18+1
CALL EBICLI(IFLD,INIVL,CLPREF,CLSUFF,INUM,ZEXT,LLBIP,LLWRI)

CALL ECHK923(INUM)

CALL LFILAF(IREP,INUM,.FALSE.)
CALL FAIRME(IREP,INUM,'KEEP')

!     ------------------------------------------------------------------

RETURN
END SUBROUTINE EINCLI5
