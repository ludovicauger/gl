SUBROUTINE BUFRDDR(CDRUN,PBUF,KBUF,KLEN,LDDR,KDATE,KTIME)

!**** SUBROUTINE BUFRDDR - DOES BUFR FILE HAVE A DDR?


!        D. VASILJEVIC   ECMWF     03/10/94

!     PURPOSE
!     -------

!        DOES THE BUFR FILE HAVE A DDR?

!**   INTERFACE
!     ---------

!        CALL BUFRDDR(CDRUN,PBUF,KBUF,KLEN,LDDR,KDATE,KTIME)

!     WHERE:
!            CDRUN = RUN TYPE
!            PBUF  = INPUT BUFFER
!            KBUF  = INPUT BUFFER
!            KLEN  = LEN. OF BUFFER
!            LDDR  = DDR PRESENCE SWITCH
!            KDATE = DATE
!            KTIME = TIME

!        BUFRDDR IS CALLED BY SUBROUTINE

!     METHOD
!     ------

!        DOES THE BUFR FILE HAVE A DDR? IF SO, THE FIRST RECORD WILL
!     CONTAIN A 16 WORD DDR PACKED WITH 8 8-BIT VALUES/WORD INTO 2
!     WORDS. BUFR FILES RETRIEVED FROM MARS DO NOT HAVE A DDR AT THE
!     BEGINNING.
!        THE DATE AND TIME OF THE BUFR FILE ARE COMPARED WITH THE DATE
!     AND TIME OF THE ANALYSIS. IF THE BUFR FILE HAS A DDR, THEN THE
!     DATE AND TIME DEFINED BY WORDS 7-11 SHOULD AGREE EXACTLY WITH
!     THE DATE AND TIME OF THE ANALYSIS. IF THERE IS NO DDR, THEN
!     SECTION 1 OF THE
!     FIRST BUFR RECORD IS EXPANDED. THE DATE AND TIME OF THIS OBS.
!     SHOULD BE WITHIN 6 HOURS OF THE ANALYSIS DATE AND TIME.

!     EXTERNALS
!     ---------

!        ENDRUN  - ERROR EXIT ROUTINE
!        GBYTES  - EXTRACT BITS FROM PACKED FIELDS (ECLIB)

!-----------------------------------------------------------------------


USE PARKIND1  ,ONLY : JPIM     ,JPRB

USE PARBUFR  , ONLY : JPBUEDL
USE COMBUFR  , ONLY : NBUCDL   ,NBUEDL   ,NBUDLEN  ,NBUDYEA  ,&
            &NBUDMON  ,NBUDDAY  ,NBUDHOU  ,NBUDMIN
USE YOMNUMC  , ONLY : NOBYTES


IMPLICIT NONE


!     DUMMY INTEGER SCALARS
INTEGER(KIND=JPIM) :: KDATE
INTEGER(KIND=JPIM) :: KLEN
INTEGER(KIND=JPIM) :: KTIME

!     DUMMY LOGICAL SCALARS
LOGICAL LDDR

CHARACTER*(*)CDRUN

!-----------------------------------------------------------------------

INTEGER(KIND=JPIM) ::IDDR   (JPBUEDL)   ,   KBUF   (KLEN   )

!-----------------------------------------------------------------------

REAL(KIND=JPRB) ::PBUF   (KLEN   )

!     LOCAL INTEGER SCALARS
INTEGER(KIND=JPIM) :: ILEN


!-----------------------------------------------------------------------


!        1.             DOES THE BUFR FILE HAVE A DDR?
!                       ------------------------------

LDDR = .FALSE.
ILEN = KLEN

!*          1.1         IF THERE IS A DDR, THE RECORD LENGTH WILL
!                       BE 2, AND THE FIRST 8 BITS WILL CONTAIN THE
!                       VALUE 16

IF(ILEN == NBUCDL) THEN
  CALL GBYTES(KBUF,IDDR,0,NOBYTES,0,NBUEDL)
  IF(IDDR(NBUDLEN) == NBUEDL)     THEN
    LDDR=.TRUE.

!*          1.1.1       DATE AND TIME IN THE DDR

    KDATE  =IDDR(NBUDDAY)+IDDR(NBUDMON)*100+IDDR(NBUDYEA)*10000
    KTIME  =IDDR(NBUDMIN)+IDDR(NBUDHOU)*100
  ENDIF
ENDIF

!*          1.2         EXIT

!*
!-----------------------------------------------------------------------


!           2.          RETURN
!                       ------

RETURN
END SUBROUTINE BUFRDDR
