SUBROUTINE READSYNOP(KSYNOP_BUFR, PCBH, PCOV, PCTT, PGRIDLAT, PGRIDLON, &
                     PDELX, PDELY, KGRIDSIZE)
IMPLICIT  NONE
!
! Arguments
!
INTEGER, INTENT(IN) :: KSYNOP_BUFR
REAL, INTENT(IN)    :: PDELX, PDELY
REAL, DIMENSION(KGRIDSIZE), INTENT(OUT) :: PCBH
REAL, DIMENSION(KGRIDSIZE), INTENT(IN)  :: PCOV, PCTT, PGRIDLAT, PGRIDLON
INTEGER, INTENT(IN) :: KGRIDSIZE
!
! Determine Cloud Base Height from SYNOP BUFR messages for HARMONIE grid
!
! Algorithm:      Sibbo van der Veen, KNMI
! Implementation: Toon Moene, KNMI, 2015
!
! Local variables
!
INTEGER NEAREST
REAL    WEIGHT(KGRIDSIZE), SUM_OF_WEIGHTS(KGRIDSIZE)
REAL    ZCLDH, ZHGT
!
INTEGER   JP3
INTEGER   JP4
INTEGER   JP5
INTEGER   JP6
INTEGER   JPMES
!
!     Constants pertaining to the BUFR message conversion.
!
PARAMETER (JP3=64)
PARAMETER (JP4=16)
PARAMETER (JP5=40000)    ! Max number of values
PARAMETER (JP6=27000)    ! Max number of values per submessage
PARAMETER (JPMES=8192)   ! Max size of BUFR message
!
!     Declarations pertaining to the BUFR message conversion.
!
INTEGER   IMES(JPMES)    ! Array containing the BUFR message read
INTEGER   ISUP(JP4)
INTEGER   ISEC0(JP3)
INTEGER   ISEC1(JP3)
INTEGER   ISEC2(JP3)
INTEGER   ISEC3(JP3)
INTEGER   ISEC4(jp4)
CHARACTER CNAMES(JP6)*64 ! Array returned with names of parameters
CHARACTER CUNITS(JP6)*24 ! Array returned with units of parameters
REAL      VALUES(JP5)    ! Array returned with real values
CHARACTER CVALS(JP5)*80  ! Array returned with character values
!
INTEGER   IREC, I, J, K, NELEM, ILEN, IERR, NSYNOPS
INTEGER   MA,MH

!     BUFR message variables
REAL CLDHEIGHT(5)
REAL CLDAMOUNT(5)
INTEGER WMOID
REAL ZLAT, ZLON
INTEGER IH

!     for busel
INTEGER   JELEM
PARAMETER (JELEM=20000)
INTEGER ITDLEN, ITDEXL
INTEGER ITDLST(JELEM), ITDEXP(JELEM)
!
PRINT*
PRINT*, 'READ SYNOP CLOUD BASE HEIGHT'
PRINT*
!
!     Initialise weights
!
SUM_OF_WEIGHTS = 0.
NSYNOPS = 0
!
!     Loop over all records (BUFR messages) in the file.
!
DO
!
!     Read the next BUFR message.
!
ILEN = JPMES
CALL PBMESR( KSYNOP_BUFR, 1, IMES, ILEN, IERR )

IF (IERR == 1) EXIT   ! Reached end of input file.

IF (IERR /= 0) THEN
   WRITE(0,*) 'GETCLOUDINFO - PBMESR RETURNS ERROR:', IERR
   CYCLE  ! Corrupted BUFR message.
ENDIF
!
!     Expand only section 1 of the BUFR message,
!     containing the fixed items.
!
CALL BUS012( &
&   ILEN,    &
&   IMES,    &
&   ISUP,    &
&   ISEC0,   &
&   ISEC1,   &
&   ISEC2,   &
&   IERR     &
&)

IF (IERR .NE. 0) THEN
   WRITE(0, *) 'GETCLOUDINFO - BUS012 RETURNS ERROR: ', IERR
   CYCLE
ENDIF

IF (.NOT. (ISEC1(6).EQ.0.AND.ISEC1(7).EQ.1) ) CYCLE  ! MUST BE SYNOP.
!
!     Decode the BUFR message : SYNOP 
!
NELEM = MIN(JP6, JP5 / ISUP(6))
CALL BUFREX(ILEN, IMES, ISUP, ISEC0, ISEC1, ISEC2, &
&        ISEC3, ISEC4, NELEM, CNAMES, CUNITS, JP5, &
&        VALUES, CVALS, IERR)

IF (IERR .NE. 0) THEN
   WRITE(0, *) 'GETCLOUDINFO - BUFREX RETURNS ERROR: ', IERR
   CYCLE
ENDIF
         
CALL BUSEL(ITDLEN,ITDLST,ITDEXL,ITDEXP,IERR)

IF (IERR .NE. 0) THEN
   WRITE(0, *) 'GETCLOUDINFO - BUSEL RETURNS ERROR: ', IERR
   CYCLE
ENDIF

DO J = 1, ISUP(6)
   MH=1
   MA=1
   DO I = 1, ISUP(5)
      K = I + NELEM*(J-1)
      IF (ITDEXP(I).EQ.1001) WMOID=NINT(VALUES(K))*1000   ! Station
      IF (ITDEXP(I).EQ.1002) WMOID=WMOID+NINT(VALUES(K))  !  Identification
      IF (ITDEXP(I).EQ.4004) IH=NINT(VALUES(K))           ! Hour of observation
      IF (ITDEXP(I).EQ.7030) ZHGT=VALUES(K)               ! Height of station
      IF (ITDEXP(I).EQ.5001) ZLAT=VALUES(K)               ! Latitude of station
      IF (ITDEXP(I).EQ.6001) ZLON=VALUES(K)               ! Longitude of station
      IF (ITDEXP(I).EQ.20013) THEN
         CLDHEIGHT(MH)=VALUES(K)
         MH=MH+1
      ENDIF
      IF (ITDEXP(I).EQ.20011) THEN
         CLDAMOUNT(MA)=VALUES(K)
         MA=MA+1
      ENDIF
   ENDDO
ENDDO
!
! Choose a representative cloud layer for cloud base
!
ZCLDH = CLDHEIGHT(1)
IF (ZCLDH < -0.1) ZCLDH = CLDHEIGHT(2)
IF (ZCLDH < -0.1) ZCLDH = CLDHEIGHT(3)
IF (ZCLDH < -0.1) ZCLDH = CLDHEIGHT(4)         
IF (CLDHEIGHT(2) > 0.1) THEN
   IF (CLDAMOUNT(2) > 2.9) THEN
      IF (CLDAMOUNT(1) < 2.1) THEN
         ZCLDH = CLDHEIGHT(2)
      ENDIF
   ENDIF
ENDIF
!
! Add station height to cloud base height
!
ZCLDH = ZCLDH + ZHGT
!
! Weigh almost all SYNOP observations of cloud base, but with a 1/distance**6 weight.
!
WHERE (ABS(ZLAT - PGRIDLAT) < 100. .AND. ABS(ZLON - PGRIDLON) < 100.)
   WEIGHT = MAX(1.E-14, 1. / ((ZLAT - PGRIDLAT)**2 + (ZLON - PGRIDLON)**2)**3)
   PCBH = (SUM_OF_WEIGHTS * PCBH + WEIGHT * ZCLDH) / (SUM_OF_WEIGHTS + WEIGHT)
   SUM_OF_WEIGHTS = SUM_OF_WEIGHTS + WEIGHT
ENDWHERE
!
! Determine nearest grid point to station
!
NEAREST = MINLOC((PGRIDLAT - ZLAT)**2 + (PGRIDLON - ZLON)**2, DIM=1)
!
! If SYNOP location is within model grid, print some statistics.
!
IF ((PGRIDLAT(NEAREST) - ZLAT)**2 + (PGRIDLON(NEAREST) - ZLON)**2 &
   <= (PDELX**2 + PDELY**2) / 4.)                                 &
   PRINT*,'STATION: ',WMOID,' LAT:',ZLAT,' LON:',ZLON,' STATION HEIGHT:',ZHGT &
         ,' CLOUD BASE HEIGHT:',ZCLDH,' MSG MASK:',PCOV(NEAREST),' MSG CTT:',PCTT(NEAREST)
!
NSYNOPS = NSYNOPS + 1
!
! Read next BUFR message
!
ENDDO
!
! All BUFR messages are read
!
PRINT*, NSYNOPS, ' SYNOPS PROCESSED'
!
END SUBROUTINE READSYNOP
