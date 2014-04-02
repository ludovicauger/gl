SUBROUTINE RDSUPRGRB

USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMGP1S0 , ONLY : GP0      ,TSLNU0   ,TILNU0   ,QLINU0 &
                     &,FSNNU0   ,TSNNU0   ,ASNNU0   ,RSNNU0 &
                     &,TRENU0   ,WRENU0 &
                     &,TLICENU0,TLMNWNU0,TLWMLNU0,TLBOTNU0,TLSFNU0 & ! ENDUTRA
                     &,HLICENU0,HLMLNU0  &                           ! ENDUTRA 
                     &,UONU0, VONU0, TONU0, SONU0 &                  ! KPP
                     &,LAINU0 , BSTRNU0, BSTR2NU0                    !CTESSEL

USE YOMDPHY  , ONLY : NCSS,NLON, NLAT, NPOI, NGPP, NLALO,NVHILO
USE YOETHF   , ONLY : RHOH2O
USE YOMGC1S  , ONLY : LMASK
USE YOESOIL1S, ONLY : RDAW
USE YOMLUN1S , ONLY : NULOUT
USE YOMLOG1S , ONLY : NDIMCDF

#ifdef DOC

!**** *RDSUPR * - Reading netCDF file containing surface prognostic fields

!     Purpose.
!     --------
!            initialization surface prognostics

!**   Interface.
!     ----------
!        *CALL* *RDSUPRGRB

!        Explicit arguments :
!        --------------------


!        Implicit arguments :
!        --------------------


!     Method.
!     -------
!       Opens a file called 'soilinit' to read relevant fields
!       In the file, fields are assumed to be stored as 
!           FIELD(LAT,LON)
!       or as
!           FIELD(NLEVS,LAT,LON)


!     Externals.
!     ----------
!       GRIB-utilities

!     Reference.
!     ----------

!     Author.
!     -------
!        Gianpaolo Balsamo, ECMWF

!     Modifications.
!     --------------
!        Original : 2006-07-27

!     ------------------------------------------------------------------

#endif
IMPLICIT NONE
!* Grib interface
!
INTEGER, PARAMETER :: JPBYTE=4,JPGRIB=1000000,JPHEAD=2048
INTEGER ISEC0(2),ISEC1(JPHEAD),ISEC2(JPHEAD),ISEC3(2),ISEC4(JPHEAD)
INTEGER IRET,IUNIT,ILENB,ILENOUTB,IWORD,IGL,INLON,ILEN,IPOINT
INTEGER II,IJ,I,J,MINL(1)
INTEGER IGRIB(JPGRIB),IFMO(12)
REAL ZSEC2(JPHEAD),ZSEC3(2),ZLATI0,ZLATO,ZLONI0,ZLONO,ZLONE,ZREAL1(JPGRIB)

!* LOCAL VARIABLES
REAL,ALLOCATABLE :: ZREAL(:)
INTEGER ICOUNT
INTEGER(KIND=JPIM) :: JL
LOGICAL :: LFIRST 


!#    2. READ GRIB
!*    Open file
CALL PBOPEN(IUNIT,'soilinit','r',IRET)
IF (IRET /= 0) THEN
  WRITE(NULOUT,'(''Error opening file , iret = '',i10)') IRET
  CALL ABORT
ENDIF
WRITE(NULOUT,*)'GRIB-FILE soilinit OPENED ON UNIT ',IUNIT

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

IGL=ISEC2(3)
INLON=ISEC2(2)
ILEN=ISEC4(1)
IF (ILEN.NE.NLALO) THEN
  WRITE (NULOUT,*) "Error on number of Gridpoints in soilinit",ILEN,NLALO
  CALL ABORT
ENDIF


ALLOCATE (ZREAL(NLALO))

!* Read surface prognostic values

LFIRST=.true.
icount=0
do
  if (.not. LFIRST) then
    IRET=0
    call pbgrib(IUNIT,IGRIB,ILENB,ILENOUTB,IRET)
    if (IRET == -1) exit
    if (IRET /= 0) then
      write(NULOUT,'(''Error reading file, iret = '',i10)') IRET
      call abort
    endif
  endif
  LFIRST=.false.
  iret=0
  CALL GRIBEX(isec0,isec1,isec2,ZSEC2,isec3,ZSEC3,isec4, &
   &            ZREAL,ILEN,igrib,jpgrib,iword,'D',iret)
  if (iret /= 0) then
    write(NULOUT,'(''Error decoding _veg file, iret = '',i10)') iret
    call abort
  endif
!*    3.0 READ SoilTemp (139-170-183-236)
  if (isec1(6) == 139) then
    TSLNU0(:,1)=PACK(ZREAL(:),LMASK)
    icount=icount+1
  else if (isec1(6) == 170) then
    TSLNU0(:,2)=PACK(ZREAL(:),LMASK)
    icount=icount+1
  else if (isec1(6) == 183) then
    TSLNU0(:,3)=PACK(ZREAL(:),LMASK)
    icount=icount+1
  else if (isec1(6) == 236 ) then
    TSLNU0(:,4)=PACK(ZREAL(:),LMASK)
    icount=icount+1

!*    3.1 READ SoilMoist (39-42)
  else if (isec1(6) == 39) then
    QLINU0(:,1)=PACK(ZREAL(:),LMASK)
    icount=icount+1
  else if (isec1(6) == 40) then
    QLINU0(:,2)=PACK(ZREAL(:),LMASK)
    icount=icount+1
  else if (isec1(6) == 41) then
    QLINU0(:,3)=PACK(ZREAL(:),LMASK)
    icount=icount+1
  else if (isec1(6) == 42) then
    QLINU0(:,4)=PACK(ZREAL(:),LMASK)
    icount=icount+1
!*    3.2 READ icetemp (35-38)
  else if (isec1(6) == 35) then
    TILNU0(:,1)=PACK(ZREAL(:),LMASK)
    icount=icount+1
  else if (isec1(6) == 36) then
    TILNU0(:,2)=PACK(ZREAL(:),LMASK)
    icount=icount+1
  else if (isec1(6) == 37) then
    TILNU0(:,3)=PACK(ZREAL(:),LMASK)
    icount=icount+1
  else if (isec1(6) == 38) then
    TILNU0(:,4)=PACK(ZREAL(:),LMASK)
    icount=icount+1

!*    3.3 READ AvgSurfT (235)
  else if (isec1(6) == 235) then
    TRENU0=PACK(ZREAL,LMASK)
    icount=icount+1
!*    3.4 READ SAlbedo (32)
  else if (isec1(6) == 32) then
    ASNNU0=PACK(ZREAL,LMASK)
    icount=icount+1
!*    3.5 READ snowdens (33)
  else if (isec1(6) == 33) then
    RSNNU0=PACK(ZREAL,LMASK)
    icount=icount+1
!*    3.6 READ SWE (141)
  else if (isec1(6) == 141) then
    FSNNU0=PACK(ZREAL,LMASK)
    icount=icount+1
!*    3.7 READ SnowT (238)
  else if (isec1(6) == 238) then
    TSNNU0=PACK(ZREAL,LMASK)
    icount=icount+1
!*    3.8 Interception 
  else if (isec1(6) == 198) then
    WRENU0=PACK(ZREAL,LMASK)
    icount=icount+1
!*    3.9 LAI Low vegetation
  else if (isec1(6) == 66) then
    LAINU0(:,1)=PACK(ZREAL,LMASK)
    icount=icount+1
!*    3.10 LAI High vegetation
  else if (isec1(6) == 67) then
    LAINU0(:,2)=PACK(ZREAL,LMASK)
    icount=icount+1

   endif
  PRINT *,icount,"GRIBCODE, MIN MAX:",isec1(6), minval(ZREAL),maxval(ZREAL)
enddo

CALL PBCLOSE(IUNIT,IRET)

    ZREAL=10._JPRB
    HLMLNU0=PACK(ZREAL,LMASK)
    icount=icount+1
    ZREAL=0._JPRB
    HLICENU0=PACK(ZREAL,LMASK)
    icount=icount+1
    ZREAL=0.5_JPRB
    TLSFNU0=PACK(ZREAL,LMASK)
    icount=icount+1
    ZREAL=288.15_JPRB    
    TLBOTNU0=PACK(ZREAL,LMASK)
    icount=icount+1
    ZREAL=288.15_JPRB    
    TLWMLNU0=PACK(ZREAL,LMASK)
    icount=icount+1
    ZREAL=288.15_JPRB    
    TLMNWNU0=PACK(ZREAL,LMASK)
    icount=icount+1
    ZREAL=273._JPRB    
    TLICENU0=PACK(ZREAL,LMASK)
    icount=icount+1
    WRITE(*,*) ' LAKE RELATED PROGNOSTIC FILES NOT FOUND IN INIT FILE'
    WRITE(*,*) ' ALL VALUES INITIALIZED TO SOMETHING  !!!'
    WRITE(*,*) ' IF LAKE POINTS EXIST THIS WILL BE BAD.... '    

    UONU0(:,:)=0.0  !KPP
    VONU0(:,:)=0.0  !KPP
    TONU0(:,:)=0.0  !KPP
    SONU0(:,:)=0.0  !KPP

!Initialize C-TESSEL Biomass reservoirs
    BSTRNU0=0._JPRB
    BSTR2NU0=0._JPRB


!* Check final values

DO JL=1,NPOI
  DO J=1,NGPP
    IF (GP0(JL,J) == -999.) THEN
      WRITE(*,*) 'ERROR SOIL INITIALISATION', JL,J
      CALL ABORT
    ENDIF
  ENDDO
ENDDO
DEALLOCATE (ZREAL)
END SUBROUTINE RDSUPRGRB
