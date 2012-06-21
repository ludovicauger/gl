      SUBROUTINE INQGRIB (CDFILE,KDATE,KTIME,KNROWS,KLONE,PLON0E,PLATE,
     &                    KNVARS,KFIELDS,KLEVTYP,KNLEVS,PA,PB)

!***  *INQGRIB*      - Return a description of a file of gridpoint GRIB
!                      data.

!     Purpose.
!     --------
!                      Return a description of a file of gridpoint GRIB
!                      data. Used for background errors.

!**   Interface .
!     ----------

!     CALL INQGRIB (CDFILE,KDATE,KTIME,KNROWS,KLONE,PLON0E,PLATE,
!    +              KNVARS,KFIELDS,KLEVTYP,KNLEVS,PA,PB)

!        Explicit arguments:
!        -------------------

!    Input:

!     *CDFILE* - Name of file containing GRIB data.

!    Outputs:

!      *KDATE*   - date of data (yyyymmdd)
!      *KTIME*   - time of data (hhmmss)
!      *KNROWS*  - numer of latitude rows
!      *KLONE*   - number of longitudes for each row of the grid
!      *PLON0E*  - 'zeroth' longitude (radians) of each row of the grid
!      *PLATE*   - latitude (radians) of each row of the grid
!      *KNVARS*  - number of variables (i.e. distinct GRIB field codes)
!      *KFIELDS* - GRIB field code of each variable.
!      *KLEVTYP* - type of level:
!                        100 = pressure levels
!                        109 = eta levels
!      *KNLEVS*  - number of levels for each variable
!      *PA, PB*  - pressure on level ilev for variable ivar is given by
!                  p = PA(ilev,ivar) + PS*PB(ilev,ivar) where ps is
!                  surface pressure

!      Note: KDATE,KTIME,KNROWS,KLONE,PLON0E,PLATE and KLEVTYP are
!            determined from the first GRIB field in the file, and are
!            assumed to be the same for all fields in the file.



!     Method.
!     -------
!      Call GRIBEX and then decypher the GRIB headers.

!     Externals.
!     ----------
!              GRIBEX   - Expand GRIB data (MARS utility routine).
!              GRPRS1   - | MARS utility routines to print information
!              GRPRS2   - | from GRIB code information blocks.
!              M01DAF   - NAG sorting routine

!     Reference.
!     ----------
!        ECMWF Research Department Documentation of the IFS.

!     Author.
!     -------
!     M. Fisher  *ECMWF*    Based on SUGRBFE (Bill Heckley), which was
!                           based in turn on CONAER (Jan Hasler).

!     Modifications.
!     --------------
!     Original: 96/04/96

!-----------------------------------------------------------------------

      USE YOMMSC   , ONLY : NINTLEN
      USE YOMCST   , ONLY : RPI      ,R
      USE YOMLUN   , ONLY : NULOUT   ,NULERR
      USE YOMGEM   , ONLY : VBH      ,VAH
      USE YOMDYN   , ONLY : SIPR
      USE YOMCT0   , ONLY : LALLOPR  ,NPRINTLEV
      USE YOMGRB   , ONLY : NGRBTBT

      IMPLICIT LOGICAL(L)

      CHARACTER (*),           INTENT(IN)  :: CDFILE
      INTEGER,                 INTENT(OUT) :: KDATE,KTIME,KNROWS,
     &                                        KNVARS,KLEVTYP
      INTEGER, DIMENSION(:),   INTENT(OUT) :: KLONE,KFIELDS,KNLEVS
      REAL,    DIMENSION(:),   INTENT(OUT) :: PLATE,PLON0E
      REAL,    DIMENSION(:,:), INTENT(OUT) :: PA,PB
! === END OF INTERFACE BLOCK ===

      PARAMETER (JPLGRI=10 000 , JPLFPD=1)
      PARAMETER (JPIB2LEN=300)
      INTEGER   ISEC0(2),ISEC1(125),IB2PAR(JPIB2LEN),ISEC3(2),ISEC4(42),
     &          IGRIB(JPLGRI)
      REAL      ZSEC3(2),ZPDATA(JPLFPD)
      REAL ZLEVEL(MIN(SIZE(PA(:,1)),SIZE(PB(:,1))),
     &           MIN(SIZE(PA(1,:)),SIZE(PB(1,:)),SIZE(KFIELDS),
     &           SIZE(KNLEVS))) 
      REAL ZSEC2 (2*MIN(SIZE(PA(:,1)),SIZE(PB(:,1)))+10)
      REAL,    ALLOCATABLE :: ZPRES(:)
      INTEGER, ALLOCATABLE :: IRANK(:)

!-----------------------------------------------------------------------

!*       0.5      Various initializations
!                 -----------------------

      ZDTOR = RPI/180.

      IMAXLAT = MIN(SIZE(KLONE),SIZE(PLATE),SIZE(PLON0E))
      IMAXLEV = MIN(SIZE(PA(:,1)),SIZE(PB(:,1)))
      IMAXVAR = MIN(SIZE(PA(1,:)),SIZE(PB(1,:)),SIZE(KFIELDS),
     &              SIZE(KNLEVS))


!-----------------------------------------------------------------------

!*       1.       READ INFORMATION BLOCKS.
!                 ------------------------

      CALL PBOPEN(IUNIT,CDFILE,'r',IRET)
      IF(IRET.NE.0) THEN
        WRITE(NULERR,*) 'INQGRIB: PROBLEM IN PBOPEN FOR FILE ''',
     &                  CDFILE,''', IRET=',IRET
        CALL ABOR1('INQGRIB: PROBLEM IN PBOPEN')
      ENDIF

      ILENBYT=NINTLEN*JPLGRI
      CALL PBGRIB(IUNIT,IGRIB,ILENBYT,ILONS,IRET)
      IF(IRET.NE.0) THEN
        WRITE(NULERR,*) 'INQGRIB: PROBLEM IN PBGRIB(FIRST CALL)'
        WRITE(NULERR,*) 'FILENAME=''',CDFILE,''', IRET=',IRET
        CALL ABOR1('INQGRIB: PROBLEM IN PBGRIB')
      ENDIF

      IRLENG = ILONS/NINTLEN

!-----------------------------------------------------------------------

!*          1.1   UNPACK INFORMATION BLOCKS

      IERR=0
      CALL GRIBEX(ISEC0,ISEC1,IB2PAR,ZSEC2,ISEC3,ZSEC3,ISEC4,ZPDATA,
     &            JPLFPD,IGRIB,JPLGRI,IRLENG,'I',IERR)

      IF (IB2PAR(3).GT.JPIB2LEN-22) THEN
        WRITE(NULERR,'('' ERROR IN SUBROUTINE INQGRIB'')')
        WRITE(NULERR,'('' ARRAY IB2PAR NOT BIG ENOUGH'')')
        WRITE(NULERR,'('' NUMBER OF LATITUDE POINTS ='',I10)')
     &        IB2PAR(3)
        CALL ABOR1 ('INQGRIB: ARRAY IB2PAR NOT BIG ENOUGH')
      ENDIF

      IF (IB2PAR(12).GT.2*IMAXLEV-10) THEN
        WRITE(NULERR,'('' ERROR IN SUBROUTINE INQGRIB'')')
        WRITE(NULERR,'('' ARRAY ZSEC2 NOT BIG ENOUGH'')')
        WRITE(NULERR,'('' NUMBER OF VERTICAL COORD PARAMS ='',I10)')
     &        IB2PAR(12)
        CALL ABOR1 ('INQGRIB: ARRAY ZSEC2 NOT BIG ENOUGH')
      ENDIF

!-----------------------------------------------------------------------

!*          1.2   EXTRACT RELEVANT INFORMATION FROM INFORMATION BLOCKS

      KDATE=ISEC1(10)*10000+ISEC1(11)*100+ISEC1(12)
      KTIME=ISEC1(13)*10000

!     CHECK GRID TYPE AND EXTRACT LONGITUDES AND LATITUDES, ETC.

      IF (IB2PAR(1).EQ.0) THEN

!       LATITUDE LONGITUDE GRID

        IERLON  = IB2PAR(2)
        KNROWS  = IB2PAR(3)

        IF (KNROWS.GT.IMAXLAT) THEN
          WRITE(NULERR,*) 'ERROR IN SUBROUTINE INQGRIB: '//
     &                    'IMAXLAT TOO SMALL'
          CALL ABOR1 ('INQGRIB: IMAXLAT TOO SMALL')
        ENDIF

        IF (IB2PAR(6).NE.128) THEN
          WRITE(NULERR,*) 'ERROR IN SUBROUTINE INQGRIB: '//
     &                    'GRIB RESOLUTION FLAG NOT 128'
          CALL ABOR1 ('INQGRIB: GRIB RESOLUTION FLAG NOT 128')
        ENDIF

        IF (IB2PAR(9).LE.0 .OR. IB2PAR(10).LE.0) THEN
          WRITE(NULERR,*) 'ERROR IN SUBROUTINE INQGRIB: '//
     &                    'LATITUDE OR LONGITUDE INCREMENT NOT POSITIVE'
          CALL ABOR1 ('INQGRIB: BAD LAT/LONG INCREMENT')
        ENDIF

        IF (IB2PAR(11).NE.0) THEN
          WRITE(NULERR,*) 'ERROR IN SUBROUTINE INQGRIB: '//
     &                    'GRIB SCANNING MODE FLAG IS NOT ZERO'
          CALL ABOR1 ('INQGRIB: NON-ZERO GRIB SCANNING MODE')
        ENDIF

        IF (IB2PAR(5)+(IERLON-1)*IB2PAR(9) .NE. IB2PAR(8)) THEN
          WRITE(NULERR,*) 'ERROR IN SUBROUTINE INQGRIB: '//
     &                    'GRID CONTAINS ZONAL WRAP-AROUND POINTS'
          CALL ABOR1 ('INQGRIB: ZONAL WRAP-AROUND POINTS')
        ENDIF

        DO JLAT=1,KNROWS
          KLONE(JLAT)  = IERLON
          PLATE(JLAT)  = ZDTOR*0.001*(IB2PAR(4) - (JLAT-1)*IB2PAR(10))
          PLON0E(JLAT) = ZDTOR*0.001*IB2PAR(5)
        ENDDO

      ELSEIF (IB2PAR(1).EQ.4) THEN

!       GAUSSIAN GRID

        KNROWS  = IB2PAR(3)

        IF (KNROWS.GT.IMAXLAT) THEN
          WRITE(NULERR,*) 'ERROR IN SUBROUTINE INQGRIB: '//
     &                    'IMAXLAT TOO SMALL'
          CALL ABOR1 ('INQGRIB: IMAXLAT TOO SMALL')
        ENDIF

        IF (IB2PAR(11).NE.0) THEN
          WRITE(NULERR,*) 'ERROR IN SUBROUTINE INQGRIB: '//
     &                    'GRIB SCANNING MODE FLAG IS NOT ZERO'
          CALL ABOR1 ('INQGRIB: NON-ZERO GRIB SCANNING MODE')
        ENDIF

        ZDLAT = ZDTOR*0.001*REAL(IB2PAR(7)-IB2PAR(4))/REAL(KNROWS-1)

        DO JLAT=1,KNROWS
          IF (IB2PAR(17).EQ.0) THEN
            KLONE(JLAT)  = IB2PAR(2)
          ELSE
            KLONE(JLAT)  = IB2PAR(22+JLAT)
          ENDIF
          PLON0E(JLAT) = ZDTOR*0.001*IB2PAR(5)
          PLATE(JLAT)  = ZDTOR*0.001*IB2PAR(4) + (JLAT-1)*ZDLAT
        ENDDO

      ELSE
        WRITE (NULERR,*) 'ERROR IN SUBROUTINE INQGRIB '//
     &                   'GRID TYPE NOT RECOGNIZED'
        CALL ABOR1 ('INQGRIB: GRID TYPE NOT RECOGNIZED')
      ENDIF

!     DETERMINE TYPE OF LEVEL

      IF (ISEC1(7).EQ.100) THEN
        KLEVTYP=100
      ELSEIF (ISEC1(7).EQ.109) THEN
        KLEVTYP=109
      ELSE
        WRITE (NULERR,*) 'ERROR IN SUBROUTINE INQGRIB '//
     &                   'LEVEL TYPE NOT RECOGNIZED'
        CALL ABOR1 ('INQGRIB: LEVEL TYPE NOT RECOGNIZED')
      ENDIF

      CALL PBCLOSE(IUNIT,IRET)
      IF(IRET.NE.0) THEN
        WRITE(NULERR,'(A,I2)')
     &   'INQGRIB: PROBLEM IN PBCLOSE(FIRST CALL), IRET=',IRET
        CALL ABOR1('INQGRIB: PROBLEM IN PBCLOSE')
      ENDIF
     

!-----------------------------------------------------------------------

!*      2.       LOOP OVER FIELDS DETERMINING FIELD CODES AND LEVELS
!                 ---------------------------------------------------

      IFM = 0
      DO JVAR=1,IMAXVAR
        KFIELDS(JVAR) = 0
        KNLEVS(JVAR)  = 0
      ENDDO    

      CALL PBOPEN(IUNIT,CDFILE,'r',IRET)
      IF(IRET.NE.0) THEN
        WRITE(NULERR,'(A,I2)')
     &   'INQGRIB: PROBLEM IN PBOPEN, IRET=',IRET
        CALL ABOR1('INQGRIB: PROBLEM IN PBOPEN')
      ENDIF

!     LOOP OVER FIELDS

      IFIELDN = 0

      READING_LOOP:DO 

!-----------------------------------------------------------------------

!*       2.1   READ FIELD

        CALL PBGRIB(IUNIT,IGRIB,ILENBYT,ILONS,IRET)
        IF(IRET.EQ.0) THEN
          IRLENG = ILONS/NINTLEN
        ELSEIF(IRET.EQ.-1) THEN

!   IF NO MORE DATA EXIT LOOP        

          EXIT READING_LOOP
        ELSE  
          WRITE(NULERR,'(A,I2)')
     &     'INQGRIB: PROBLEM IN PBGRIB(SEC. CALL), IRET=',IRET
          CALL ABOR1('INQGRIB: PROBLEM IN PBGRIB')
        ENDIF
        IFIELDN = IFIELDN + 1

!-----------------------------------------------------------------------

!*       2.2   UNPACK INFORMATION BLOCKS AND FIELD

        CALL GRIBEX(ISEC0,ISEC1,IB2PAR,ZSEC2,ISEC3,ZSEC3,ISEC4,ZPDATA,
     &              JPLFPD,IGRIB,JPLGRI,IRLENG,'I',IERR)

!-----------------------------------------------------------------------

!*       2.3   EXTRACT FIELD DETAILS

        IPAR = ISEC1(6)

!   ASSIGN THE FIELD A NOMINAL PRESSURE FOR SORTING

        IF(IPAR.EQ.NGRBTBT) THEN
          ZELEV = ISEC1(8)               ! TOVS channel number
        ELSEIF (KLEVTYP.EQ.100) THEN
          ZELEV = ISEC1(8)*100.          ! Pressure in Pa
        ELSEIF (KLEVTYP.EQ.109) THEN
          IF (IB2PAR(12).EQ.0) THEN
            ZPM = VAH(ISEC1(8)-1) + SIPR*VBH(ISEC1(8)-1)
            ZPP = VAH(ISEC1(8)  ) + SIPR*VBH(ISEC1(8)  )
          ELSE
            ZPM =       ZSEC2(ISEC1(8)+10)
     &           + SIPR*ZSEC2(ISEC1(8)+10+IB2PAR(12)/2)
            ZPP =       ZSEC2(ISEC1(8)+11)
     &           + SIPR*ZSEC2(ISEC1(8)+11+IB2PAR(12)/2)
          ENDIF
          ZELEV = 0.5*(ZPM+ZPP)
        ELSE
          WRITE (NULERR,*) 'ERROR: unrecognized level type in INQGRIB'
          CALL ABOR1 ('INQGRIB: UNRECOGNIZED LEVEL TYPE')
        ENDIF

!        IS THIS A NEW FIELD?

        DO JF=1,IFM
          IF (KFIELDS(JF).EQ.IPAR) THEN
!           EXISTING FIELD
            IF = JF
            GOTO 234
          ENDIF
        ENDDO

!        NEW FIELD

        IF (IFM.EQ.IMAXVAR) THEN
          WRITE(NULERR,'(''0ERROR IN SUBROUTINE INQGRIB,'',
     &              '' IMAXVAR TOO SMALL'')')
          CALL ABOR1 ('INQGRIB: IMAXVAR TOO SMALL')
        ENDIF
        IFM = IFM + 1
        IF  = IFM
        KFIELDS(IF) = IPAR
 234    CONTINUE

!       IS THIS A NEW LEVEL?
        DO JL=1,KNLEVS(IF)
          IF (ZLEVEL(JL,IF).EQ.ZELEV) THEN
!              EXISTING LEVEL
            IL = JL
            WRITE(NULOUT,'(''0DUPLICATE FIELD NO:'',I3,'' PAR/LEV:'',
     &         I3,''/'',F7.0)') IFIELDN,IPAR,ZELEV
            CYCLE READING_LOOP
          ENDIF
        ENDDO

!        NEW LEVEL FOR THIS FIELD?

        IF (KNLEVS(IF).EQ.IMAXLEV) THEN
          WRITE(NULERR,'('' ERROR IN SUBROUTINE INQGRIB,'',
     &                '' IMAXLEV TOO SMALL'')')
          CALL ABOR1 ('INQGRIB: IMAXLEV TOO SMALL')
        ENDIF
        KNLEVS(IF) = KNLEVS(IF) + 1
        IL  = KNLEVS(IF)
        ZLEVEL(IL,IF) = ZELEV
        IF(NPRINTLEV.GE.1) THEN
          WRITE(NULOUT,'('' INQGRIB: FOUND FIELD NO:'',I3,'' PAR/LEV:'',
     &     I3,''/'',F7.0)') IFIELDN,IPAR,ZELEV
        ENDIF

!        EXTRACT LEVEL INFORMATION

        IF(IPAR.EQ.NGRBTBT) THEN
          PA(IL,IF) = ISEC1(8)               ! TOVS channel number
          PB(IL,IF) = 0.
        ELSEIF (KLEVTYP.EQ.100) THEN
          PA(IL,IF) = ISEC1(8)*100.
          PB(IL,IF) = 0.
        ELSEIF (KLEVTYP.EQ.109) THEN
          IF (IB2PAR(12).EQ.0) THEN
            PA(IL,IF) = 0.5*(VAH(ISEC1(8)-1)+VAH(ISEC1(8)  ))
            PB(IL,IF) = 0.5*(VBH(ISEC1(8)-1)+VBH(ISEC1(8)  ))
          ELSE
            PA(IL,IF) = 0.5*(ZSEC2(ISEC1(8)+10)+ZSEC2(ISEC1(8)+11))
            PB(IL,IF) = 0.5*(ZSEC2(ISEC1(8)+10+IB2PAR(12)/2)
     &                       +ZSEC2(ISEC1(8)+11+IB2PAR(12)/2))
          ENDIF
        ENDIF

      ENDDO READING_LOOP

      KNVARS = IFM

!-----------------------------------------------------------------------

!*       3.    CLOSE THE FILE

      CALL PBCLOSE(IUNIT,IRET)
      IF(IRET.NE.0) THEN
        WRITE(NULERR,'(A,I2)')
     &   'INQGRIB: PROBLEM IN PBCLOSE(SEC. CALL), IRET=',IRET
        CALL ABOR1('INQGRIB: PROBLEM IN PBCLOSE')
      ENDIF

!*       4.    SORT PA AND PB IN ORDER OF INCREASING PRESSURE

      DO JVAR=1,KNVARS
        ALLOCATE (ZPRES(KNLEVS(JVAR)),IRANK(KNLEVS(JVAR)))
        IF (LALLOPR) THEN
          WRITE(NULOUT,9990) 'ZPRES    ',SIZE(ZPRES),SHAPE(ZPRES)
          WRITE(NULOUT,9990) 'IRANK    ',SIZE(IRANK),SHAPE(IRANK)
        ENDIF
        ZPRES(:) = PA(1:KNLEVS(JVAR),JVAR)+SIPR*PB(1:KNLEVS(JVAR),JVAR)

        IFAIL=1
        CALL M01DAF (ZPRES, 1, KNLEVS(JVAR), 'A', IRANK, IFAIL)
        IF (IFAIL.NE.0) THEN
          WRITE(NULOUT,9990) 'INQGRIB: M01DAF RETURNED IFAIL=',IFAIL
          CALL ABOR1 ('INQGRIB: M01DAF RETURNED NON-ZERO RETURN CODE')
        ENDIF

        DO JLEV=1,KNLEVS(JVAR)
          ZPRES(JLEV) = PA(IRANK(JLEV),JVAR)
        ENDDO
        PA(1:KNLEVS(JVAR),JVAR) = ZPRES

        DO JLEV=1,KNLEVS(JVAR)
          ZPRES(JLEV) = PB(IRANK(JLEV),JVAR)
        ENDDO
        PB(1:KNLEVS(JVAR),JVAR) = ZPRES

        DEALLOCATE (ZPRES,IRANK)
        IF (LALLOPR) WRITE(NULOUT,9991) 'ZPRES    '
        IF (LALLOPR) WRITE(NULOUT,9991) 'IRANK    '
      ENDDO

 9990 FORMAT(1X,'ARRAY ',A10,' ALLOCATED ',8I8)
 9991 FORMAT(1X,'ARRAY ',A10,' DEALLOCATED ')

!-----------------------------------------------------------------------

      RETURN
      END SUBROUTINE INQGRIB
