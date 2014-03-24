SUBROUTINE SUGC1S(NCID,LOPLEFT)
USE PARKIND1  ,ONLY : JPIM ,JPRB
USE YOMDPHY  , ONLY : NCSS,NLON ,NLAT ,NLALO,NPOI,ISLAB,NSLAB,DZLAT,DZLON, NVHILO,NTILES
USE YOMCST   , ONLY : RPI      ,ROMEGA
USE YOMGC1S  , ONLY : RCORI    ,GEMU     ,GSQM2    ,GELAM    ,&
            &GELAT    ,GECLO    ,GESLO    ,LMASK
USE YOMLOG1S , ONLY : NDIMCDF &
           &,LWREFL   ,LWRWAT   ,LWRSUB   ,LWRSUS   ,LWREVA &
           &,LWRCLD   ,LWRGG    ,LWRCLM   &
	   &,CFSURF,CFOUT,LWRLKE &
           &,LWROCP   ,LWROCD   ,LWROCR &
           &,LWRCO2   ,LWRVEG   ,LWRVTY &
           &,LWREXT   ,LWRBIO   ,LWRTIL
USE YOESOIL1S, ONLY : RDAW
USE YOMLUN1S , ONLY : NPOSGG ,NPOSEFL   ,NPOSRES, NPOSWAT &
                     &,NPOSSUS,NPOSSUB   ,NPOSEVA   ,NPOSCLD &
                     &,NPOSCLM, NULNAM, NULOUT,NPOSLKE &
                     &,NPOSRESO ,NPOSOCP  ,NPOSOCD &
                     &,NPOSCO2  ,NPOSVEG  ,NPOSEXT &
                     &,NPOSBIO  ,NPOSTIL  ,NPOSVTY 

#ifdef DOC

!**** *SUGC1S*  - Routine to initialize geometry parameters

!     Purpose.
!     --------
!           Initialize geometry parameters of the one-column surface model

!**   Interface.
!     ----------

!     *CALL* SUGC1S(NCID)

!     Explicit arguments :
!     --------------------
!        NCID : NETCDF INPUT FILE UNIT
!         LOPLEFT: FLAG INDICATING WHETHER MORE POINTS NEED TO BE DONE

!        Implicit arguments :
!        --------------------

!     Method.
!     -------


!     Externals.
!     ----------

!     Reference.
!     ----------
!        ECMWF Research Department documentation 
!        of the one-column surface model

!     Author.
!     -------
!        Jean-Francois Mahfouf and Pedro Viterbo  *ECMWF*

!     Modifications.
!     --------------
!        Original : 95-03-22
!        BART VD HURK (KNMI) READING COORDINATES FROM NETCDF
!        E. DUTRA - NEW OUTPUT FILE - LAKES : 04/07/2008
!        Y. Takaya  Ocean mixed layer output file : 07/10/2008
!     ------------------------------------------------------------------
#endif
USE YOMDPHY  , ONLY : DZLAT,DZLON
IMPLICIT NONE
INTEGER NCID
LOGICAL LOPLEFT		! FLAG FOR RUNNING MORE GRID POINTS

! Local variables
REAL(KIND=JPRB) :: ZLAT,ZLON,ZZZ,ZDLO,ZDLA
INTEGER(KIND=JPIM) :: ICT,JLA,JLO,JK,J,JVT,JTILE
INTEGER(KIND=JPRB), PARAMETER :: JPNCDF=19

!* Netcdf interface
INTEGER(KIND=JPIM) :: NPOS,NVARID,IERR,NX,NY
INTEGER(KIND=JPIM) :: ISTART1(1),ICOUNT1(1)
INTEGER(KIND=JPIM) :: IPOS(JPNCDF)
LOGICAL LPOS(JPNCDF)
REAL*8,ALLOCATABLE :: ZBOT(:)
INTEGER,ALLOCATABLE :: IVT(:),ITILE(:)


#include "namgc1s.h"
#include "netcdf.inc"
!     ------------------------------------------------------------------

IF (CFSURF == 'netcdf')THEN

  CALL RDCOOR(NCID,LOPLEFT)

ELSEIF (CFSURF == 'grib')THEN

  CALL RDCOORGRB(LOPLEFT)

ELSE

!*         1.  DEFAULTS VALUES.
!              ----------------

!     RLAT : Latitude
!     RLON : Longitude

  NPOI = NLALO
  ALLOCATE (GELAM(NPOI))
  ALLOCATE (GELAT(NPOI))
  ALLOCATE (LMASK(NPOI))

  ALLOCATE (DZLAT(NPOI))
  ALLOCATE (DZLON(NPOI))

  RLAT = 45.00
  RLON = 00.00
  RMASK= 1.

!      ----------------------------------------------------------------

!*       2.    READ NAMELIST.
!              --------------

  REWIND(NULNAM)
  READ(NULNAM,NAMGC1S)

! no more points left to read
  LOPLEFT=.FALSE.

! fudge for mixt formats ASCII/NETCDF
  DZLAT=RLAT
  DZLON=RLON



!*        3.  CONVERSION FROM DEGREES TO RADIANS.
!             -----------------------------------

  GELAT(1)=RLAT*RPI/180.
  GELAM(1)=RLON*RPI/180.

  IF (GELAM(1) < 0.) THEN
    GELAM(1)=GELAM(1)+2.*RPI
  ENDIF

!*        4.  MASK.
!             -----------------------------------

 
  LMASK(1)=(ABS(RMASK-1.) < 0.0001)

!      ----------------------------------------------------------------

!*       5.    PRINT PART OF YOMGC1S.
!              ----------------------

  WRITE(UNIT=NULOUT,FMT='('' GELAT='',E12.5,'' GELAM='',E12.5)')&
   &GELAT(1),GELAM(1)

ENDIF

!*       6.    WRITE COORDINATES TO NETCDF OUTPUT FILES.
!              ----------------------


IF (CFOUT == 'netcdf')THEN
  IF (ISLAB == 1) THEN
    ALLOCATE (ZBOT(NCSS))
    ZBOT(1)=0.5*RDAW(1)
    DO JK=2,NCSS
      ZBOT(JK)=ZBOT(JK-1)+0.5*(RDAW(JK-1)+RDAW(JK))
    ENDDO

    ALLOCATE (IVT(NVHILO))
    DO JVT=1,NVHILO
      IVT(JVT)=JVT
    ENDDO
    ALLOCATE (ITILE(NTILES))
    DO JTILE=1,NTILES
      ITILE(JTILE)=JTILE
    ENDDO  

    IPOS(1)=NPOSGG
    IPOS(2)=NPOSEFL
    IPOS(3)=NPOSWAT
    IPOS(4)=NPOSRES
    IPOS(5)=NPOSSUS
    IPOS(6)=NPOSSUB
    IPOS(7)=NPOSEVA
    IPOS(8)=NPOSCLD
    IPOS(9)=NPOSCLM
    IPOS(10)=NPOSLKE
    IPOS(11)=NPOSOCD
    IPOS(12)=NPOSOCP
    IPOS(13)=NPOSRESO

  IPOS(14)=NPOSCO2 !CTESSEL
  IPOS(15)=NPOSBIO !CTESSEL
  IPOS(16)=NPOSVEG !CTESSEL
  IPOS(17)=NPOSEXT !CTESSEL
  IPOS(18)=NPOSTIL !CTESSEL
  IPOS(19)=NPOSVTY !CTESSEL


    LPOS(1)=LWRGG
    LPOS(2)=LWREFL
    LPOS(3)=LWRWAT
    LPOS(4)=.TRUE.
    LPOS(5)=LWRSUS
    LPOS(6)=LWRSUB
    LPOS(7)=LWREVA
    LPOS(8)=LWRCLD
    LPOS(9)=LWRCLM
    LPOS(10)=LWRLKE
    LPOS(11)=LWROCD
    LPOS(12)=LWROCP
    LPOS(13)=LWROCR

  LPOS(14)=LWRCO2 !CTESSEL
  LPOS(15)=LWRBIO !CTESSEL
  LPOS(16)=LWRVEG !CTESSEL
  LPOS(17)=LWREXT !CTESSEL
  LPOS(18)=LWRTIL !CTESSEL
  LPOS(19)=LWRVTY !CTESSEL
    
    IF(NDIMCDF == 2)THEN
      NX=NLON
      NY=NLAT
    ELSE
      NX=NLALO
      NY=NLALO
    ENDIF

    DO J=1,JPNCDF
      IF(LPOS(J))THEN
        NPOS = IPOS(J)
        IF(IPOS(J).EQ.NPOSRES .OR. IPOS(J).EQ.NPOSSUB .OR. &
       &   IPOS(J).EQ.NPOSGG .OR. IPOS(J).EQ.NPOSWAT .OR. &
       &   IPOS(J).EQ.NPOSCLM )THEN
          NVARID = NCVID(NPOS, 'nlevs', IERR)
          ISTART1(1)=1
          ICOUNT1(1)=NCSS
          CALL NCVPT (NPOS, NVARID, ISTART1, ICOUNT1, ZBOT, IERR)
        ENDIF


        IF(IPOS(J).EQ.NPOSVEG .OR. IPOS(J).EQ.NPOSVTY )THEN
          NVARID = NCVID(NPOS, 'vtype', IERR)
          ISTART1(1)=1
          ICOUNT1(1)=NVHILO
          CALL NCVPT (NPOS, NVARID, ISTART1, ICOUNT1, IVT, IERR)
        ENDIF
        IF(IPOS(J).EQ.NPOSTIL)THEN
          NVARID = NCVID(NPOS, 'tile', IERR)
          ISTART1(1)=1
          ICOUNT1(1)=NTILES
          CALL NCVPT (NPOS, NVARID, ISTART1, ICOUNT1, ITILE, IERR)
        ENDIF
        IF(NDIMCDF == 2)THEN
          NX=NLON
          NY=NLAT
        ELSE
          NX=NLALO
          NY=NLALO
        ENDIF


        NVARID = NCVID(NPOS, 'lat', IERR)
        ISTART1(1)=1
        ICOUNT1(1)=NY
        CALL NCVPT (NPOS, NVARID, ISTART1, ICOUNT1, DZLAT, IERR)
        NVARID = NCVID(NPOS, 'lon', IERR)
        ISTART1(1)=1
        ICOUNT1(1)=NX
        CALL NCVPT (NPOS, NVARID, ISTART1, ICOUNT1, DZLON, IERR)
        IF(NDIMCDF == 1)THEN
          ISTART1(1)=1
          ICOUNT1(1)=NLALO
          NVARID = NCVID(NPOS, 'Grid_Mask_x', IERR)
!          CALL NCVPT (NPOS, NVARID, ISTART1, ICOUNT1, 0, IERR)
          NVARID = NCVID(NPOS, 'Grid_Mask_y', IERR)
!          CALL NCVPT (NPOS, NVARID, ISTART1, ICOUNT1, 0, IERR)
        ENDIF
      ENDIF
    ENDDO
    DEALLOCATE (ZBOT)
    DEALLOCATE (ITILE)
    DEALLOCATE (IVT)

  ENDIF
ENDIF


!*        7.  COMPUTATION OF GEOMETRY PARAMETERS.
!             -----------------------------------

IF(ISLAB > 1)THEN
  DEALLOCATE (RCORI)
  DEALLOCATE (GEMU)
  DEALLOCATE (GSQM2)
  DEALLOCATE (GECLO)
  DEALLOCATE (GESLO)
ENDIF
ALLOCATE (RCORI(NPOI))
ALLOCATE (GEMU(NPOI))
ALLOCATE (GSQM2(NPOI))
ALLOCATE (GECLO(NPOI))
ALLOCATE (GESLO(NPOI))

DO ICT = 1,NPOI
  GEMU(ICT)=SIN(GELAT(ICT))
  GSQM2(ICT)=COS(GELAT(ICT))
  GESLO(ICT)=SIN(GELAM(ICT))
  GECLO(ICT)=COS(GELAM(ICT))
  RCORI(ICT)=2.*ROMEGA*GEMU(ICT)
ENDDO
RETURN
END SUBROUTINE SUGC1S
