SUBROUTINE BUFRFOT(KBOBTYP,KBCDTYP,KBOTSQNO,KBCDSQNO,&
                   &KSUP,KSEC0,KSEC1,KSEC2,KSEC3,KSEC4,KKEY,&
                   &KDIM1,KDIM2,&
                   &KTDLST,KTDLEN,KTDEXP,KTDEXL,&
                   &CDNAMES,CDUNITS,CDVALS,PVALUES,&
                   &LDFAIL,LDPRINT                         )

!**** SUBROUTINE BUFRFOT - PROCESS INPUT AIREP

!        D. VASILJEVIC     ECMWF     04/07/94

!     PURPOSE
!     -------

!        PROCESS INPUT AIREP

!**   INTERFACE
!     ---------

!        CALL BUFRFOT(KBOBTYP,KBCDTYP,KBOTSQNO,KBCDSQNO
!                     KSUP,KSEC0,KSEC1,KSEC2,KSEC3,KSEC4,KKEY
!                     KDIM1,KDIM2
!                     KTDLST,KTDLEN,KTDEXP,KTDEXL
!                     CDNAMES,CDUNITS,CDVALS,PVALUES
!                     LDFAIL,LDPRINT                              )
!     WHERE:
!            KBOBTYP = BUFR OBS. TYPE (CMA)
!            KBCDTYP = BUFR CODE TYPE (CMA)
!            KBOTSQNO= BUFR OBS. TYPE SQ. NO.
!            KBCDSQNO= BUFR CODE TYPE SQ. NO.
!            KSUP    = BUFR SUP. ARRAY
!            KSEC0   = BUFR SECTION 0
!            KSEC1   = BUFR SECTION 1
!            KSEC2   = BUFR SECTION 2
!            KSEC3   = BUFR SECTION 3
!            KSEC4   = BUFR SECTION 4
!            KKEY    = BUFR KEY
!            KDIM1   = DIMENSION 1
!            KDIM2   = DIMENSION 2
!            KTDLST  = BUFR EXPANDED DESCRIPTORS  
!            KTDEXP  = BUFR EXPANDED DESCRIPTORS  
!            CDNAMES = BUFR EXPANDED NAMES
!            CDUNITS = BUFR EXPANDED UNITS
!            CDVALS =
!            PVALUES= EXPANDED VALUES
!            LLPRINT = PRINT IF FAILS
!            LLFAIL  = FAIL SWITCH  

!        BUFRFOT IS CALLED BY SUBROUTINE

!     METHOD
!     ------

!        THE EXPANDED BUFR DESCRIPTORS, NAMES AND UNITS ARRAYS ARE
!     CHECKED TO SEE IF THEY AGREE WITH THE EXPECTED FORMAT.


!     EXTERNALS
!     ---------

!        PRTBUFR  - PRINT OUT EXPANDED BUFR REPORT

!     MODIFICATIONS
!     -------------

!		A. DETHOF	3/7/2002	Include check on extended BUFR length for
!								new reo3 bufr which includes o3, T and PWC

!-----------------------------------------------------------------------


USE PARKIND1  ,ONLY : JPIM     ,JPRB

USE COMBUFR  , ONLY : NBUFRLN  ,NPSUP    ,NPSEC0   ,NPSEC1   ,&
            &NPSEC2   ,NPSEC3   ,NPSEC4   ,NPKEY    ,NPELEM   ,&
            &LBFCFAIL ,NBDRFPOS ,NBINSPOS
USE COMBUFRN , ONLY : NBDESCR
USE COMBUFRC , ONLY : CBNAMES  ,CBUNITS
USE YOMBOCTP , ONLY : NBOTLSUR ,NBOTUPAS ,NBSSTRO3
USE YOMNUMC  , ONLY : NMDI ,RUPMLIM  ,RDWMLIM
USE YOMIOD   , ONLY : NOUT


IMPLICIT NONE


!     DUMMY INTEGER SCALARS
INTEGER(KIND=JPIM) :: KBCDSQNO
INTEGER(KIND=JPIM) :: KBCDTYP
INTEGER(KIND=JPIM) :: KBOBTYP
INTEGER(KIND=JPIM) :: KBOTSQNO
INTEGER(KIND=JPIM) :: KDIM1
INTEGER(KIND=JPIM) :: KDIM2
INTEGER(KIND=JPIM) :: KTDEXL
INTEGER(KIND=JPIM) :: KTDLEN
INTEGER(KIND=JPIM) :: ISINS 

!     DUMMY LOGICAL SCALARS
LOGICAL LDFAIL
LOGICAL LDPRINT
LOGICAL LLBFCFAIL

INTEGER(KIND=JPIM) ::&
 &KSUP   (NPSUP  )   ,   KSEC0  (NPSEC0)    ,    KSEC1 (NPSEC1)&
 &,KSEC2  (NPSEC2 )   ,   KSEC3  (NPSEC3)    ,    KSEC4 (NPSEC4)&
 &,KKEY   (NPKEY  )&

 &,KTDLST (NPELEM )   ,   KTDEXP (NPELEM )

!-----------------------------------------------------------------------

REAL(KIND=JPRB) ::PVALUES(KDIM1,KDIM2)

!-----------------------------------------------------------------------

CHARACTER*(*)CDVALS (KDIM1,KDIM2)

!-----------------------------------------------------------------------

CHARACTER*(*)CDNAMES(NPELEM     )

!-----------------------------------------------------------------------

CHARACTER*(*)CDUNITS(NPELEM     )

!-----------------------------------------------------------------------

CHARACTER*64 CLRAIN

!     LOCAL INTEGER SCALARS
INTEGER(KIND=JPIM) :: ILIM, J


!-----------------------------------------------------------------------

!*

!        1.             TEST FOR EXPECTED BUFR FORMAT
!                       -----------------------------


LLBFCFAIL = LBFCFAIL

!*          1.1         TEST FOR DESCRIPTOR, NAMES AND UNITS

CLRAIN = 'TOTAL PRECIPITATION PAST'
ILIM   = NBUFRLN (KBCDSQNO,KBOTSQNO)

IF(KBCDTYP == NBSSTRO3)        THEN
   IF(NBINSPOS(KBCDSQNO) == NMDI    )      THEN
     WRITE(NOUT,'(''BUFRFOT; SATELLITE INS. POS. NOT DEFINED'')')
     CALL ABOR1('SUBROUTINE BUFRFOT')
   ELSE
     IF(.NOT.(PVALUES(NBINSPOS(KBCDSQNO),1) >= RDWMLIM.AND.&
        &PVALUES(NBINSPOS(KBCDSQNO),1) <= RUPMLIM     )) THEN
        ISINS  = NINT(PVALUES(NBINSPOS(KBCDSQNO),1))
     ENDIF
  
! shorter bufr length if not MIPAS (161), GOMOS (172) or MLS (386)
     IF(ISINS /= 161. .OR. ISINS /= 172. .OR. ISINS /= 386) THEN
        ILIM = ILIM-2
     ENDIF
! change QI cdnames for old reo3 data
     IF(CDNAMES(25) == 'QUALITY INFORMATION TABLE') &
         CDNAMES(25) = 'QUALITY INFORMATION'
   ENDIF
ENDIF


DO J=1,ILIM
  IF(CDNAMES(J) == CBNAMES(J,KBCDSQNO,KBOTSQNO).AND.&
   &CDUNITS(J) == CBUNITS(J,KBCDSQNO,KBOTSQNO).AND.&
   &KTDEXP (J) == NBDESCR(J,KBCDSQNO,KBOTSQNO)     )    GO TO 120

!*          1.1.1       CHECK IF LAND SURFACE RAIN INFO.

  IF(KBOBTYP == NBOTLSUR)          THEN
    IF(CDNAMES(J)(1:24) == CLRAIN)                      GO TO 120
  ENDIF

!*          1.1.2       CHECK IF UPPERAIR

  IF(KBOBTYP == NBOTUPAS)          THEN

!*          1.1.2.1      CHECK FOR 0 DELAYED DESCRIPTOR REPLICATION FACTOR

    IF(NBDRFPOS(KBCDSQNO,KBOTSQNO) /= NMDI ) THEN
      IF(NINT(PVALUES(NBDRFPOS(KBCDSQNO,KBOTSQNO),1)) == 0 ) THEN
        LLBFCFAIL = .FALSE.
        GO TO 140
      ENDIF
    ENDIF
  ENDIF

!*          1.1.3       FAIL

  LDFAIL = .TRUE.

!*          1.1.4       PRINT

  140 CONTINUE
  IF(LDPRINT)                                            THEN
    IF(LLBFCFAIL)       THEN
      WRITE(NOUT,'(''0ERROR IN SUBROUTINE BUFRFOT'')')
    ELSE
      WRITE(NOUT,'(''0WARNING IN SUBROUTINE BUFRFOT'')')
    ENDIF
    WRITE(NOUT,'('' OBSERVATION DOES NOT HAVE'','' EXPECTED FORMAT'')')
    WRITE(NOUT,'('' BUFR OBS. TYPE: '',I10)') KBOBTYP
    WRITE(NOUT,'('' BUFR CODE TYPE: '',I10)') KBCDTYP
    WRITE(NOUT,'('' NOT MACTHED ELEMENT IS AT POS.: '',I5)') J
    WRITE(NOUT,'('' BUFR NAME    : '',A)')   CDNAMES(J)
    WRITE(NOUT,'('' EXPECTED NAME: '',A)') CBNAMES(J,KBCDSQNO,KBOTSQNO)
    WRITE(NOUT,'('' BUFR UNIT    : '',A)')   CDUNITS(J)
    WRITE(NOUT,'('' EXPECTED UNIT: '',A)')CBUNITS(J,KBCDSQNO,KBOTSQNO)
    WRITE(NOUT,'('' BUFR DES.    : '',I10)') KTDEXP (J)
    WRITE(NOUT,'('' EXPECTED DES.: '',I10)')NBDESCR(J,KBCDSQNO,KBOTSQNO)
    IF(LLBFCFAIL)       THEN
      CALL PRTBUFR(1,1,&
       &KSUP,KSEC0,KSEC1,KSEC2,KSEC3,KSEC4,KKEY,&
       &KTDLST,KTDLEN,KTDEXP,KTDEXL,&
       &PVALUES,CDNAMES,CDUNITS,CDVALS,KDIM1,KDIM2)
    ENDIF
!     ELSE
!        WRITE(NOUT,'(''0WARNING IN SUBROUTINE BUFRFOT'')')
!        WRITE(NOUT,'('' OBSERVATION DOES NOT HAVE''
!    1                '' EXPECTED FORMAT'')')
!        WRITE(NOUT,'('' BUFR OBS. TYPE: '',I10)') KBOBTYP
!        WRITE(NOUT,'('' BUFR CODE TYPE: '',I10)') KBCDTYP
!        WRITE(NOUT,'('' NOT MATCHED ELEMENT IS AT POS.: '',I5)') J
!        WRITE(NOUT,'('' BUFR NAME    : '',A)')   CDNAMES(J)
!        WRITE(NOUT,'('' EXPECTED NAME: '',A)') 
!    1                   CBNAMES(J,KBCDSQNO,KBOTSQNO)
!        WRITE(NOUT,'('' BUFR UNIT    : '',A)')   CDUNITS(J)
!        WRITE(NOUT,'('' EXPECTED UNIT: '',A)')
!    1                   CBUNITS(J,KBCDSQNO,KBOTSQNO)
!        WRITE(NOUT,'('' BUFR DES.    : '',I10)') KTDEXP (J)
!        WRITE(NOUT,'('' EXPECTED DES.: '',I10)')
!    1                   NBDESCR(J,KBCDSQNO,KBOTSQNO)
  ENDIF

!*          1.1.5       EXIT

  GO TO 2

!*          1.2         CLOSE THE LOOP

  120 continue
ENDDO
!*
!-----------------------------------------------------------------------

!        2.             RETURN
!                       ------
2 CONTINUE
RETURN
END SUBROUTINE BUFRFOT
