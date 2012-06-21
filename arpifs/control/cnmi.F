      SUBROUTINE CNMI


      USE YOMLUN   , ONLY : NSAVSP
      USE YOMNMIA  , ONLY : NVMOD    ,NVMODPP  ,LSTDNMI  ,LNMIDB   ,
     &            LEXTIDE  ,LTIDCEP  ,LINITER  ,LACUMTND ,LIFILT
      USE YOMSP    , ONLY : SPA3     ,SPA2
      USE YOMCT0   , ONLY : NCONF    ,LIODTND
      USE YOMMP    , ONLY : NUMVMO

#ifdef DOC

!**** *CNMI*  - CONTROL NORMAL MODE INITIALIZATION

!     Purpose.
!     --------

!        To control the normal mode initialization.

!**   Interface.
!     ----------
!        *CALL* *CNMI

!        Explicit arguments :
!        --------------------
!        None

!        Implicit arguments :
!        --------------------
!        None

!     Method.
!     -------
!        See documentation

!     Externals.
!     ----------
!        *SUTIDE*   -  PREPARE FOR HANDLING OF TIDAL SIGNAL :
!                        Read previous data on the tidal file, and set up
!                        the array TIDE in YOMNMI.
!        *SUALLPT*  -  ALLOCATE SPACE FOR PHYSICAL GRID POINT TENDENCIES
!        *CNTACTND* -  CONTROL THE ACCUMULATION OF PHYSICAL TENDENCIES
!        *SUUNLPT*  -  RELEASE SPACE USED BY GRID POINT TENDENCIES
!        *FLTMODE*  -  FILTERING OF ACCUMULATED PHYSICAL TENDENCIES
!        *SUINIF*   -  RESTORE ORIGINAL CONTENTS OF "SP3" ARRAYS
!        *CMAC*     -  NORMAL-MODE INITIALIZATION
!        *UPDTIDE*  -  UPDATE THE TIDAL FILE :
!                        Write the total (adiabatic + filtered physic) ten-
!                        dencies for all m=1 and m=2 wavenumbers, read from the
!                        array TIDE of YOMNMI and written on the unit NTIDE.


!     Reference.
!     ----------
!        ECMWF Research Department documentation of the IFS

!     Author.
!     -------
!        Bill Heckley  *ECMWF*

!     Modifications.
!     --------------
!        Original : 90-04-11
!        P. Marquet : 91-10-15 : CALLS to SUTIDE AND UPDTIDE activated.
!        P. Marquet : 91-11-14 : restore the CALL SUSPEC (diab. NNMI purpose)
!                                (it was desactivated in cycle 7...)
!        cycle 8    : 91-12-03 : CALL SUSPEC replaced by CALL SUINIF(0)
!        ????????   : 93-??-?? : spectral arrays saved on NSAVSP
!        D. Giard   : 93-05-04 : (temporary?) correction of bug in I/O on NSAVSP
!        D. Giard   : 93-05-24 : CACUMTND --> CNTACTND
!     ------------------------------------------------------------------
#endif
      IMPLICIT LOGICAL(L)

!      -----------------------------------------------------------

!*       1.    SET SWITCHES FOR INITIALIZATION.
!              --------------------------------

      LINITER = .TRUE.

!      -----------------------------------------------------------

!*       2.    PREPARE FOR HANDLING  OF  TIDAL SIGNALS.
!*             OPEN AND START THE UPDATING OF THE FILE.
!              ----------------------------------------


!     Open the unit NTIDE if needed. Read previous data on this tidal
!     file NTIDE. Cancel the out of range data. Set up the array
!     TIDE in YOMNMI.

      IF (LEXTIDE.AND.LTIDCEP) CALL SUTIDE

!      -----------------------------------------------------------

!*       3.    ACCUMULATION OF DIABATIC TENDENCIES.
!              ------------------------------------

      IF (LNMIDB.AND.LTIDCEP) THEN
        LACUMTND = .TRUE.

!*       3.0   SAVE SP3
!              --------

        IF (NCONF.NE.1) THEN
          REWIND(NSAVSP)
          WRITE(NSAVSP) SPA3
          WRITE(NSAVSP) SPA2
        ENDIF

!        3.1  Allocate space for physical tendencies
        IF (.NOT.LIODTND) CALL SUALLPT

!        3.2  Carry out short forecast and accumulate physical tendencies
        CALL CNTACTND

!        3.3  Release space occupied by the grid-point physical tendencies.
!             (At this stage the physical tendencies are in the SP3 arrays)
        IF (.NOT.LIODTND) CALL SUUNLPT

      ENDIF
      LACUMTND = .FALSE.

!      -----------------------------------------------------------

!*       4.    FILTER THE ACCUMULATED TENDENCIES.
!              ----------------------------------

      IF (LNMIDB.AND.LTIDCEP) THEN
        LIFILT = .TRUE.
!        Project the contents of the SP3 arrays onto normal-modes
!        and filter. Save filtered fields in the array "FILT" (YOMNMI)
!        FLTMODE is called with LINITER=.TRUE. ==> MOPRJ will be called
!        in FLTMODE with IMODE=0 (no proj. requested) and ISPACE=2 (output
!        left in Hough space)
        CALL FLTMODE(NVMOD,NVMODPP,NUMVMO)

!        4.1  Restore the original contents of the SP3 arrays.
!             (for diabatic NNMI purpose, restore the initial
!              data after that the physical tendencies are
!              accumulated, including the surface data...)
        CALL SUINIF(0)

!        4.2  Restore the original contents of the SP3 arrays.
!             (for VARIATIONAL purpose, only the spectral data,
!              not the surface ones...)
        IF (NCONF.NE.1) THEN
          REWIND(NSAVSP)
          READ (NSAVSP) SPA3
          READ (NSAVSP) SPA2
          CLOSE(NSAVSP)
        ENDIF

      ENDIF

!      -----------------------------------------------------------

!*       5.    NORMAL-MODE INITIALIZATION.
!              ---------------------------

      LIFILT = .FALSE.
!     Project the contents of the SP3 arrays onto normal-modes,
!     initialize and project initialized fields back into spectral space.

      CALL CMAC

!      -----------------------------------------------------------

!*       6.    UPDATE AND CLOSE THE TIDAL FILE.
!              --------------------------------

!     Write the present total tendencies on the file NTIDE.
!     Close the unit NTIDE.

      IF (LEXTIDE.AND.LTIDCEP) CALL UPDTIDE

!      -----------------------------------------------------------

!*       7.    RESET MODEL SWITCHES TO ORIGINAL SETTINGS.
!              ------------------------------------------

      LINITER = .FALSE.
      LSTDNMI = .FALSE.
!      -----------------------------------------------------------

      RETURN
      END SUBROUTINE CNMI
