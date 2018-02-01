SUBROUTINE READVEC(YDGEOMETRY,CDFILE,PRITZ,PBLTOP,LDJB,LD_READ_O3,KIOPROC,YDSP3)

!*** *READVEC*

!   Purpose.
!   --------
!      To read a GRIB-format vector into SPA3JB and SPA2JB, or into
!      SPA3 and SPA3. 

!      If LDJB==T then the input file is required to contain fields for
!      all variables in SPA3JB and SPA2JB. (In this case, LD_READ_O3 is
!      ignored. In addition, if "pbltop" is present, the input file
!      should contain boundary-layer top.

!      If LDJB==F (deprecated) then the following fields only are read:
!      vorticity, divergence, temperature, specific humidity, ozone (if
!      the model includes ozone, LD_READ_O3 is true or not present), lnsp
!      and boundary-layer top (if "pbltop" is present).

!   Interface.
!   ----------

!      CALL READVEC (CDFILE)

!   Explicit Inputs:
!                     cdfile  -- name of file containing the vector
!                     ldjb    -- .TRUE. (default) => read into SPA3JB
!                                and SPA2JB (otherwise SPA3 and SPA2)
!                     ld_read_o3  -- .TRUE. (default) => read ozone
!                                    .FALSE. Do not read ozone
!                                    NB: ld_read_o3 is ignored if LDJB==.T.
!                     kioproc -- rank of the processor doing the reading
!   Explicit Output:
!                     pritz   -- optional argument. Used to return the
!                                ritz value of a singular vector
!                     pbltop  -- optional argument. Height of boundary layer

!   Externals.
!   ----------

!   Reference.
!   ----------

!   Author.
!   -------
!    Mike Fisher *ECMWF*  21/11/95

!   Modifications.
!   --------------
!    M.Hamrud      01-Oct-2003 CY28 Cleaning
!    M.Hamrud      01-Dec-2003 CY28R1 Cleaning
!    M.Hamrud      01-May-2006 Generalized IO scheme
!    H.Varella     01-March-2011 Consider the rank of the processor doing the reading
!    O.Marsden       August 2016 Replace use of SPA3 by new YDSP3 argument
!-----------------------------------------------------------------------

USE GEOMETRY_MOD , ONLY : GEOMETRY
USE PARKIND1 , ONLY : JPIM, JPRB
USE YOMHOOK  , ONLY : LHOOK, DR_HOOK
USE YOM_GRIB_CODES  , ONLY : NGRBVO, NGRBD, NGRBT, NGRBQ, NGRBO3, NGRBLNSP, NGRBBLH  
USE IOSTREAM_MIX , ONLY : SETUP_IOSTREAM, SETUP_IOREQUEST, IO_GET, IO_INQUIRE,&
 & CLOSE_IOSTREAM, TYPE_IOSTREAM , TYPE_IOREQUEST, CLOSE_IOREQUEST
USE YOMJG    , ONLY : JB_STRUCT
USE YOMVAR   , ONLY : LFCOBS
USE SPECTRAL_FIELDS_MOD, ONLY : SPECTRAL_FIELD, ASSIGNMENT(=)

IMPLICIT NONE

TYPE(GEOMETRY)             ,INTENT(IN)    :: YDGEOMETRY
CHARACTER(LEN=*)           ,INTENT(IN)    :: CDFILE
REAL(KIND=JPRB)   ,OPTIONAL,INTENT(OUT)   :: PRITZ 
REAL(KIND=JPRB)   ,OPTIONAL,INTENT(OUT)   :: PBLTOP(YDGEOMETRY%YRGEM%NGPTOT) 
LOGICAL           ,OPTIONAL,INTENT(IN)    :: LDJB
LOGICAL           ,OPTIONAL,INTENT(IN)    :: LD_READ_O3
INTEGER(KIND=JPIM),OPTIONAL,INTENT(IN)    :: KIOPROC
TYPE(SPECTRAL_FIELD),OPTIONAL,INTENT(INOUT) :: YDSP3

LOGICAL :: LLJB, LL_READ_O3
INTEGER(KIND=JPIM) :: I2D,I3D,IRITZGBH1,IRITZGBH2,J3D,J2D,ICODE
INTEGER(KIND=JPIM) :: IGRIB2D(100),IGRIB3D(100)
REAL(KIND=JPRB),ALLOCATABLE :: ZSPA3(:,:,:),ZSPA2(:,:)
TYPE(TYPE_IOSTREAM)  :: YL_IOSTREAM
TYPE(TYPE_IOREQUEST) :: YL_IOREQUEST
REAL(KIND=JPRB) :: ZHOOK_HANDLE

IF (LHOOK) CALL DR_HOOK('READVEC',0,ZHOOK_HANDLE)
ASSOCIATE(YDDIM=>YDGEOMETRY%YRDIM,YDDIMV=>YDGEOMETRY%YRDIMV,YDGEM=>YDGEOMETRY%YRGEM, YDMP=>YDGEOMETRY%YRMP)
ASSOCIATE(NRESOL=>YDDIM%NRESOL, NSPEC2=>YDDIM%NSPEC2, &
 & NFLEVL=>YDDIMV%NFLEVL, &
 & NGPTOT=>YDGEM%NGPTOT, &
 & NPSP=>YDMP%NPSP)

IF (PRESENT(LDJB)) THEN
  LLJB=LDJB
ELSE
  LLJB=.TRUE.
ENDIF

IF (PRESENT(LD_READ_O3)) THEN
  LL_READ_O3=LD_READ_O3
ELSE
  LL_READ_O3=.TRUE.
ENDIF

IF (LLJB) THEN
  I2D=JB_STRUCT%JB_DATA%SPJB%NS2G
  I3D=JB_STRUCT%JB_DATA%SPJB%NS3D
  IGRIB2D(1:I2D)=JB_STRUCT%JB_DATA%SPJB%NGRIB2
  IGRIB3D(1:I3D)=JB_STRUCT%JB_DATA%SPJB%NGRIB3

  IF (PRESENT(PBLTOP) .AND. &
   &  .NOT.ANY(JB_STRUCT%SPJB_VARS_INFO(:)%IGRIBCODE==NGRBBLH)) THEN
    I2D=I2D+1
    IGRIB2D(I2D) = NGRBBLH
  ENDIF
ELSEIF (LFCOBS .OR. LL_READ_O3 .OR. &
      & .NOT.ANY(JB_STRUCT%SPJB_VARS_INFO(:)%IGRIBCODE==NGRBO3)) THEN
  IF (PRESENT(PBLTOP)) THEN
    I3D=4
    I2D=2
    IGRIB2D(1:I2D)=(/NGRBLNSP,NGRBBLH/)
    IGRIB3D(1:I3D)=(/NGRBVO,NGRBD,NGRBT,NGRBQ/)
  ELSE
    I3D=4
    I2D=1
    IGRIB2D(1:I2D)=(/NGRBLNSP/)
    IGRIB3D(1:I3D)=(/NGRBVO,NGRBD,NGRBT,NGRBQ/)
  ENDIF
ELSE
  IF (PRESENT(PBLTOP)) THEN
    I3D=5
    I2D=2
    IGRIB2D(1:I2D)=(/NGRBLNSP,NGRBBLH/)
    IGRIB3D(1:I3D)=(/NGRBVO,NGRBD,NGRBT,NGRBQ,NGRBO3/)
  ELSE
    I3D=5
    I2D=1
    IGRIB2D(1:I2D)=(/NGRBLNSP/)
    IGRIB3D(1:I3D)=(/NGRBVO,NGRBD,NGRBT,NGRBQ,NGRBO3/)
  ENDIF
ENDIF
ALLOCATE(ZSPA3(NFLEVL,NSPEC2,I3D))
ALLOCATE(ZSPA2(NSPEC2,I2D))

IF (PRESENT(KIOPROC)) THEN
  CALL SETUP_IOSTREAM(YL_IOSTREAM,'CIO',TRIM(CDFILE),CDMODE='r',KIOMASTER=KIOPROC,LDNOHELP=.TRUE.)
ELSE
  CALL SETUP_IOSTREAM(YL_IOSTREAM,'CIO',TRIM(CDFILE),CDMODE='r',KIOMASTER=1,LDNOHELP=.TRUE.)
ENDIF
CALL SETUP_IOREQUEST(YL_IOREQUEST,'SPECTRAL_FIELDS',LDGRIB=.TRUE.,KRESOL=NRESOL,&
 & KGRIB3D=IGRIB3D(1:I3D),KGRIB2D=IGRIB2D(1:I2D),KCHUNKSIZE=1)

CALL IO_GET(YL_IOSTREAM,YL_IOREQUEST,PR2=ZSPA2,PR3=ZSPA3)

IF(PRESENT(PRITZ)) THEN
  CALL IO_INQUIRE(YL_IOSTREAM,YL_IOREQUEST,LDREAD=.FALSE.,&
 & KRITZ1=IRITZGBH1,KRITZ2=IRITZGBH2)
  PRITZ = IRITZGBH2*EXP( LOG(10._JPRB)*IRITZGBH1 )
ENDIF

CALL CLOSE_IOREQUEST(YL_IOREQUEST)
CALL CLOSE_IOSTREAM(YL_IOSTREAM)

IF (LLJB) THEN
  JB_STRUCT%JB_DATA%SPJB%SP3D=ZSPA3
  IF (NPSP==1) JB_STRUCT%JB_DATA%SPJB%SP2D=ZSPA2(:,1:JB_STRUCT%JB_DATA%SPJB%NS2G)
ELSE
!--- store in SPA3/SPA2 (retained for compatability with sv codes)
  DO J3D=1,I3D
    ICODE=IGRIB3D(J3D)
    IF (ICODE == NGRBVO) THEN
      YDSP3%VOR(:,:) =  ZSPA3(:,:,J3D)
    ELSEIF (ICODE == NGRBD) THEN
      YDSP3%DIV(:,:) = ZSPA3(:,:,J3D)
    ELSEIF (ICODE == NGRBT) THEN
      YDSP3%T  (:,:) =  ZSPA3(:,:,J3D)
    ELSEIF (ICODE == NGRBQ) THEN
      YDSP3%Q  (:,:) =  ZSPA3(:,:,J3D)
    ELSEIF (ICODE == NGRBO3) THEN
      YDSP3%O3 (:,:) =  ZSPA3(:,:,J3D)
    ENDIF
  ENDDO
  DO J2D=1,I2D
    ICODE=IGRIB2D(J2D)
    IF (ICODE == NGRBLNSP) THEN
      YDSP3%SP(:) = ZSPA2(:,J2D)
    ENDIF
  ENDDO
ENDIF

IF(PRESENT(PBLTOP)) THEN
  DO J2D=1,I2D
    ICODE=IGRIB2D(J2D)
    IF (ICODE == NGRBBLH) THEN
      PBLTOP(:) = ZSPA2(:,J2D)
    ENDIF
  ENDDO
ENDIF

DEALLOCATE(ZSPA3)
DEALLOCATE(ZSPA2)

END ASSOCIATE
END ASSOCIATE
IF (LHOOK) CALL DR_HOOK('READVEC',1,ZHOOK_HANDLE)
END SUBROUTINE READVEC
