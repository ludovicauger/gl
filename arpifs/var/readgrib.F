      SUBROUTINE READGRIB (CDFILE,KNVARS,KFIELDS,KNLEVS,PA,PB,PGRID)

!***  *READGRIB*     - Read and decode GRIB format Forecast error file
!                      as produced by the OI analysis.

!     Purpose.
!     --------
!        The first-guess forecast error file from the OI has been
!        archived by MARS in GRIB format. This has to be read and decoded
!        for use within the IFS.

!**   Interface .
!     ----------

!        CALL READGRIB (CDFILE,KFIELDS,KNLEVS,PA,PB,PGRID)

!        Explicit arguments:
!        -------------------

!    Inputs:

!     *CDFILE*  - Name of file to be read.
!     *KNVARS*  - Number of variables (field codes) to be read.
!     *KFIELDS* - List of field codes to be read.
!     *KNLEVS*  - Number of levels to be read.
!     *PA, PB*  - Parameters defining levels to be read.

!    Output:

!     *PGRID* - Gridpoint data

!        Implicit arguments:
!        -------------------

!     Method.
!     -------

!     Externals.
!     ----------
!              GRIBEX   - Expand GRIB data (MARS utility routine).

!     Reference.
!     ----------
!        ECMWF Research Department Documentation of the IFS.

!     Author.
!     -------
!        Mike Fisher ECMWF

!     Modifications.
!     --------------
!     Original: 16:04:96

!-----------------------------------------------------------------------

      USE YOMMSC   , ONLY : NINTLEN
      USE YOMLUN   , ONLY : NULOUT
      USE YOMGEM   , ONLY : VBH      ,VAH
      USE YOMDYN   , ONLY : SIPR
      USE YOMCT0   , ONLY : LALLOPR
      USE YOMGRB   , ONLY : NGRBTBT

      IMPLICIT LOGICAL(L)

      CHARACTER (*),           INTENT(IN)  :: CDFILE
      INTEGER,                 INTENT(IN)  :: KNVARS
      INTEGER, DIMENSION(:),   INTENT(IN)  :: KFIELDS,KNLEVS
      REAL, DIMENSION(:,:),    INTENT(IN)  :: PA,PB
      REAL, DIMENSION(:,:),    INTENT(OUT) :: PGRID
! === END OF INTERFACE BLOCK ===



      PARAMETER (JPLGRI=10 000 )
      PARAMETER (JPIB2LEN=300)
      INTEGER   ISEC0(2),ISEC1(125),IB2PAR(JPIB2LEN),ISEC3(2),ISEC4(42),
     &          IGRIB(JPLGRI)
      REAL      ZSEC3(2),ZPDATA(SIZE(PGRID(:,1)))
      REAL,  ALLOCATABLE :: ZSEC2(:)
      LOGICAL LLREAD(SIZE(PGRID(1,:)))

!-----------------------------------------------------------------------

!*       1.       Various initializations
!                 -----------------------

      LLREAD(:) = .FALSE.
      IMAXLEVS = MAXVAL(KNLEVS(1:KNVARS))
      ALLOCATE (ZSEC2(2*(IMAXLEVS+1)+10))
      IF (LALLOPR) WRITE(NULOUT,9990) 'ZSEC2    ',SIZE(ZSEC2),
     &  SHAPE(ZSEC2)

      ILFPD = SIZE(PGRID(:,1))

!-----------------------------------------------------------------------

!*       2.       READ AND DECODE FIELDS
!                 ----------------------

      CALL PBOPEN(IUNIT,CDFILE,'r',IRET)
      IF(IRET.NE.0) THEN
        WRITE(NULOUT,'(A,I2)')
     &   'READGRIB: PROBLEM IN PBOPEN, IRET=',IRET
        CALL ABOR1('READGRIB: PROBLEM IN PBOPEN')
      ENDIF

!     LOOP OVER FIELDS

      READING_LOOP:DO

!*       2.1   READ FIELD

        ILENBYT=NINTLEN*JPLGRI
        CALL PBGRIB(IUNIT,IGRIB,ILENBYT,ILONS,IRET)
        IF(IRET.EQ.0) THEN
          IRLENG = ILONS/NINTLEN
        ELSEIF(IRET.EQ.-1) THEN

!   IF NO MORE DATA EXIT LOOP        

          EXIT READING_LOOP
        ELSE  
          WRITE(NULOUT,'(A,I2)')
     &     'READGRIB: PROBLEM IN PBGRIB(SEC. CALL), IRET=',IRET
          CALL ABOR1('READGRIB: PROBLEM IN PBGRIB')
        ENDIF

!*       2.2   UNPACK INFORMATION BLOCKS AND FIELD

        CALL GRIBEX(ISEC0,ISEC1,IB2PAR,ZSEC2,ISEC3,ZSEC3,ISEC4,ZPDATA,
     &            ILFPD,IGRIB,JPLGRI,IRLENG,'D',IERR)

!        LOOK UP THE FIELD CODE IN KFIELDS

        IF = 0
        DO
          IF=IF+1
          IF (IF.GT.KNVARS) CYCLE READING_LOOP
          IF (ISEC1(6).EQ.KFIELDS(IF)) EXIT
        ENDDO

!        LOOK UP THE LEVEL IN THE PA AND PB ARRAYS

        IF (ISEC1(6).EQ.NGRBTBT) THEN
          ZELEV1 = ISEC1(8)
        ELSEIF (ISEC1(7).EQ.100) THEN
          ZELEV1 = ISEC1(8)*100.
        ELSEIF (ISEC1(7).EQ.109) THEN
          IF (IB2PAR(12).EQ.0) THEN
            ZPM = VAH(ISEC1(8)-1) + SIPR*VBH(ISEC1(8)-1)
            ZPP = VAH(ISEC1(8)  ) + SIPR*VBH(ISEC1(8)  )
          ELSE
            ZPM =       ZSEC2(ISEC1(8)+10)
     &       + SIPR*ZSEC2(ISEC1(8)+10+IB2PAR(12)/2)
            ZPP =       ZSEC2(ISEC1(8)+11)
     &       + SIPR*ZSEC2(ISEC1(8)+11+IB2PAR(12)/2)
          ENDIF
          ZELEV1 = 0.5*(ZPM+ZPP)
        ENDIF

        IL = 0
        DO
          IL=IL+1
          IF (IL.GT.KNLEVS(IF)) CYCLE READING_LOOP
          ZELEV2 = PA(IL,IF) + SIPR*PB(IL,IF)
!L40          IF (ABS(ZELEV2-ZELEV1).LT.1E-2*ZELEV1) EXIT
        IF (ABS(ZELEV2-ZELEV1).LT.MIN(1.,1E-2*ZELEV1)) EXIT
        ENDDO

!        IS THIS A NEW FIELD?

        IFLDOFF = SUM(KNLEVS(1:IF-1))
        IF (LLREAD(IL+IFLDOFF)) CYCLE READING_LOOP

!        COPY DATA INTO PGRID

        LLREAD(IL+IFLDOFF) = .TRUE.
        PGRID(:,IL+IFLDOFF) = ZPDATA(1:SIZE(PGRID(:,1)))

      ENDDO READING_LOOP

!-----------------------------------------------------------------------

!*       3.    CLOSE THE FILE

      CALL PBCLOSE(IUNIT,IRET)
      IF(IRET.NE.0) THEN
        WRITE(NULOUT,'(A,I2)')
     &   'INQGRIB: PROBLEM IN PBCLOSE(SEC. CALL), IRET=',IRET
        CALL ABOR1('INQGRIB: PROBLEM IN PBCLOSE')
      ENDIF

!        4.   CHECK EVERTHING HAS BEEN READ

      LLFAIL = .FALSE.
      IOFF = 0
      DO JVAR=1,KNVARS
        DO JLEV=1,KNLEVS(JVAR)
          IOFF = IOFF+1
          IF (.NOT.LLREAD(IOFF)) THEN
            LLFAIL = .TRUE.
            WRITE (NULOUT,*) 'READGRIB did not read fieldcode ',
     &                       KFIELDS(JVAR),' level ',JLEV
          ENDIF
        ENDDO
      ENDDO

      IF (LLFAIL) CALL ABOR1 ('READGRIB: FAILED TO READ ALL FIELDS')
      DEALLOCATE (ZSEC2)
      IF (LALLOPR) WRITE(NULOUT,9991) 'ZSEC2    '

 9990 FORMAT(1X,'ARRAY ',A10,' ALLOCATED ',8I8)
 9991 FORMAT(1X,'ARRAY ',A10,' DEALLOCATED ')

!-----------------------------------------------------------------------

      RETURN
      END SUBROUTINE READGRIB
