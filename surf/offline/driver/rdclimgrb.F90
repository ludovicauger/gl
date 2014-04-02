SUBROUTINE RDCLIMGRB
USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOEPHY   , ONLY : LEVGEN, LEFLAKE, LEOCML   


#ifdef DOC

!**** *RDCLIMGRB * - Reading GRIB file containing surface climate fields

!     Purpose.
!     --------
!            initialization surface characteristics

!**   Interface.
!     ----------
!        *CALL* *RDCLIMGRB

!     Explicit arguments :
!     --------------------


!        Implicit arguments :
!        --------------------


!     Method.
!     -------
!       Opens a file called 'surfclim' to read relevant fields
!       In the file, fields are assumed to be stored as 
!           FIELD(LAT,LON)
!       or
!           FIELD(MONTH,LAT,LON)


!     Externals.
!     ----------
!       GRIB-utilities

!     Reference.
!     ----------

!     Author.
!     -------
!        Gianpaolo Balsamo *ECMWF*

!     Modifications.
!     --------------
!        Original : 2006-07-27
!     G. Balsamo     1/8/2008  : Reading lake related fields (cover and depth)
!     Y. Takaya     2008-10-07 : Implement an ocean mixed layer model 
!     ------------------------------------------------------------------

#endif

USE YOMGPD1S , ONLY : GPD &
                     &,VFZ0F,VFALBF,VFZ0H,VFITM,VFGEO &
                     &,VFALUVP,VFALUVD,VFALNIP,VFALNID &
                     &,VFCVL &
                     &,VFCVH,VFTVL,VFTVH,VFSST,VFCI,VFSOTY &
                     &,VFSDOR,VFLDEPTH,VFCLAKE &
                     &,VFZO,VFHO,VFHO_INV,VFDO,VFOCDEPTH,VFADVT &
                     &,VFADVS, VFTRI0, VFTRI1, VFSWDK_SAVE 
USE YOMCC1S  , ONLY : GPCC,VCALB
USE YOMGC1S  , ONLY : LMASK
USE YOMDPHY  , ONLY : NLON, NLAT, NPOI, NVSF, NGCC, NLALO
USE YOMLUN1S , ONLY : NULOUT
USE YOMLOG1S , ONLY : NDIMCDF

IMPLICIT NONE

!* Grib interface
!
INTEGER, PARAMETER :: JPBYTE=4,JPGRIB=1000000,JPHEAD=2048
INTEGER ISEC0(2),ISEC1(JPHEAD),ISEC2(JPHEAD),ISEC3(2),ISEC4(JPHEAD)
INTEGER IRET,IUNIT,ILENB,ILENOUTB,IWORD,IGL,INLON,IPOINT
INTEGER ICOUNT,IUNERR
INTEGER II,IJ,I,J,MINL(1)
INTEGER IGRIB(JPGRIB),IFMO(12)
REAL ZSEC2(JPHEAD),ZSEC3(2),ZLATI0,ZLATO,ZLONI0,ZLONO,ZLONE,ZREAL1
REAL,ALLOCATABLE :: ZIIN(:),ZIOUT(:)
REAL,ALLOCATABLE :: PLAT_GG(:)
REAL,ALLOCATABLE :: KLON_GG(:)
REAL*4,ALLOCATABLE :: ZREAL(:)
REAL*4,ALLOCATABLE :: ZREAL3(:,:)
LOGICAL :: LFIRST


!* open file
CALL PBOPEN(IUNIT,'surfclim','r',IRET)
IF (IRET /= 0) THEN
  WRITE(NULOUT,'(''Error opening file , iret = '',i10)') IRET
  CALL ABORT
ENDIF
WRITE(NULOUT,*)'GRIB-FILE surfclim OPENED ON UNIT ',IUNIT

!* check the dimensions
ILENB=JPGRIB * JPBYTE
IRET=0
CALL PBGRIB(IUNIT,IGRIB,ILENB,ILENOUTB,IRET)
IF (IRET /= 0) THEN
  WRITE(NULOUT,'(''Error opening file , iret = '',i10)') IRET
  CALL ABORT
ENDIF

IRET=0
CALL GRIBEX(ISEC0,ISEC1,ISEC2,ZSEC2,ISEC3,ZSEC3,ISEC4, &
 &            ZREAL1,1,IGRIB,JPGRIB,IWORD,'J',IRET)
IF (IRET /= 0) THEN
  WRITE(NULOUT,'(''Error decoding first record, iret = '',i10)') IRET
  CALL ABORT
ENDIF
!CALL PBCLOSE(IUNIT, IRET)

IGL=ISEC2(3)
INLON=ISEC2(2)
NLALO=ISEC4(1)
PRINT *,"NLAT*NLON=",NLALO

ALLOCATE (ZREAL(NLALO))
!
!!* Read surface climate values
!
!CALL PBOPEN(IUNIT,'surfclim','r',IRET)

!* -- albedo
ALLOCATE (ZREAL3(NLALO,12))
!*    3.1 READ LSM AND MONTHLY ALBEDO
LFIRST=.true.
icount=0
do
  if (.not. LFIRST) then
    IRET=0
    call pbgrib(IUNIT,IGRIB,ILENB,ILENOUTB,IRET)
    if (IRET == -1) exit
    if (IRET /= 0) then
      write(iunerr,'(''Error reading file, iret = '',i10)') IRET
      call abort
    endif
  endif
  LFIRST=.false.
  iret=0
  CALL GRIBEX(isec0,isec1,isec2,ZSEC2,isec3,ZSEC3,isec4, &
   &            ZREAL,NLALO,igrib,jpgrib,iword,'D',iret)
  if (iret /= 0) then
    write(iunerr,'(''Error decoding _veg file, iret = '',i10)') iret
    call abort
  endif
  if (isec1(6) == 174) then
    ZREAL3(:,isec1(11))=ZREAL
    icount=icount+1
    WRITE(NULOUT,*) isec1(11),"GRIBCODE, MIN MAX:",isec1(6), minval(ZREAL),maxval(ZREAL)
  endif
enddo
IF (ICOUNT.NE.12) THEN
  WRITE(iunerr,*) 'Error on monthly albedo, months=',icount
! CALL ABORT
ENDIF
CALL PBCLOSE(IUNIT, IRET)

DO J=1,12
  WRITE(NULOUT,'(A6,I2.2)')'ALBEDO',J
  VCALB(:,J)=PACK(ZREAL3(:,J),LMASK)
ENDDO
VFALBF(:)=SUM(VCALB,DIM=2)/12.
VFALUVP=VFALBF
VFALUVD=VFALBF
VFALNIP=VFALBF
VFALNID=VFALBF

CALL PBOPEN(IUNIT,'surfclim','r',IRET)
LFIRST=.true.
icount=0
do
  if (.not. LFIRST) then
    IRET=0
    call pbgrib(IUNIT,IGRIB,ILENB,ILENOUTB,IRET)
    if (IRET == -1) exit
    if (IRET /= 0) then
      write(iunerr,'(''Error reading file, iret = '',i10)') IRET
      call abort
    endif
  endif
  LFIRST=.false.
  iret=0
  CALL GRIBEX(isec0,isec1,isec2,ZSEC2,isec3,ZSEC3,isec4, &
   &            ZREAL,NLALO,igrib,jpgrib,iword,'D',iret)
  if (iret /= 0) then
    write(iunerr,'(''Error decoding _veg file, iret = '',i10)') iret
    call abort
  endif

!!* -- momentum roughness
  if (isec1(6) == 173) then
    VFZ0F=PACK(ZREAL,LMASK)

!* -- heat roughness (log)
  else if (isec1(6) == 234) then
    VFZ0H=PACK(EXP(ZREAL),LMASK)

!* -- land sea mask
  else if (isec1(6) == 172) then
    VFITM=PACK(ZREAL,LMASK)

!* -- surface geopotential
  else if (isec1(6) == 129) then
    VFGEO=PACK(ZREAL,LMASK)

!* -- low vegetation coverage
  else if (isec1(6) == 27) then
    VFCVL=PACK(ZREAL,LMASK)

!* -- high vegetation coverage
  else if (isec1(6) == 28) then
    VFCVH=PACK(ZREAL,LMASK)

!* -- low vegetation type
  else if (isec1(6) == 29) then
    VFTVL=PACK(ZREAL,LMASK)

!* -- high vegetation type
  else if (isec1(6) == 30) then
    VFTVH=PACK(ZREAL,LMASK)
  endif
  IF (LEVGEN) THEN
!* -- soil type
    if (isec1(6) == 43) then
      VFSOTY=PACK(ZREAL,LMASK)
    endif
!* -- orographic variance
    if (isec1(6) == 160) then
      VFSDOR=PACK(ZREAL,LMASK)
    endif
  ELSE
      VFSOTY=0.
      VFSDOR=0.
  ENDIF
  IF (LEFLAKE) THEN
!* -- lake fraction
    if (isec1(6) == 26) then
      VFCLAKE=PACK(ZREAL,LMASK)
    endif
!* -- lake depth
!    if (isec1(6) == 96) then
      ZREAL=30.
      VFLDEPTH=PACK(ZREAL,LMASK)
!    endif
  ELSE
      VFCLAKE=0.
      VFLDEPTH=0.
  ENDIF

! variables of the ocean mixed layer model are defined in RDOCEAN_ML

  WRITE(NULOUT,*) "GRIBCODE, MIN MAX:",isec1(6), minval(ZREAL),maxval(ZREAL)

!* -- SST
! check presence
!VFSST=PACK(ZREAL,LMASK)
VFSST=283.
!* -- SEA ICE FRACTION
! check presence
!VFCI=PACK(ZREAL,LMASK)
VFCI=0.

ENDDO
CALL PBCLOSE(IUNIT, IRET)

!  IF (LEOCML) THEN
     VFZO(:,:)=0.
     VFHO(:,:)=0.
     VFHO_INV(:,:)=0.
     VFDO(:,:)=0.
     VFOCDEPTH(:)=0.
     VFADVT(:,:)=0.
     VFADVS(:,:)=0.
     VFTRI0(:,:)=0.
     VFTRI1(:,:)=0.
     VFSWDK_SAVE(:,:)=0.
!KPP DEBUG
  WRITE(*,*) 'RDCLIMGRB CALLED, VFTRI, VFSWDK_SAVE, VFOCDEPTH... RESET'
!KPP DEBUG


!  ENDIF

!* Check final values

DO II=1,NPOI
  DO J=1,NVSF
    IF (GPD(II,J) == -999.) THEN
      WRITE(*,*) 'UNCORRECT SURFACE PROPERTIES IN RDCLIMGRB'
      WRITE(*,*)II,J
      CALL ABORT
    ENDIF
  ENDDO
  DO J=1,NGCC
    DO IJ=1,12
      IF (GPCC(II,IJ,J) == -999.) THEN
        WRITE(*,*)'UNCORRECT SURFACE SEASONAL PROPERTIES IN RDCLIMGRB'
        CALL ABORT
      ENDIF
    ENDDO
  ENDDO
ENDDO

DEALLOCATE (ZREAL)
DEALLOCATE (ZREAL3)
END SUBROUTINE RDCLIMGRB
