      SUBROUTINE OBINSSP(PLAT   ,PLON,
     &                   KOBTYP ,KCDTYP ,KOTMAP ,KOCMAP ,
     &                   KBOBTYP,KBCDTYP,KBOTMAP,KBOCMAP,
     &                   KSTID  ,KPHASE ,KCHAN  ,KINS   ,KDPT,
     &                   KINSPEC,KINSTP                         )

!**** SUBROUTINE  OBINSSP - OBS. INSTRUMENT SPECIFICATIONS


!        D. VASILJEVIC     ECMWF     04/07/94

!     PURPOSE
!     -------

!        DEFINE OBS. INSTRUMENT SPECIFICATIONS

!**   INTERFACE
!     ---------

!        CALL OBINSSP(PLAT   ,PLON,
!                     KOBTYP ,KCDTYP ,KOTMAP ,KOCMAP ,
!                     KBOBTYP,KBCDTYP,KBOTMAP,KBOCMAP,
!                     KSTID  ,KPHASE ,KCHAN  ,KINS   ,KDPT,
!                     KINSPEC,KINSTP                       )
!     WHERE:
!           PLAT    = LATITUDE
!           PLON    = LONGITUDE
!           KOBTYP  = CMA OBS. TYPE
!           KCDTYP  = CMA OBS. CODE TYPE
!           KOTMAP  = MAPPED CMA OBS. TYPE
!           KOCMAP  = MAPPED CMA CODE TYPE
!           KBOBTYP = BUFR OBS. TYPE
!           KBCDTYP = BUFR OBS. CODE TYPE
!           KBOTMAP = MAPPED BUFR OBS. TYPE
!           KBOCMAP = MAPPED BUFR CODE TYPE
!           KSTID   = STATION ID.
!           KPHASE  = PHASE OF THE FLIGHT
!           KCHAN   = SATELLITE CHANNELS
!           KINS    = SATELLITE INSTRUMENT
!           KDPT    = SATELLITE DATA PROCESSING TEHNIQUE
!           KINSPEC = INSTRUMENT SPECIFIOCATION STORE WORD
!           KINSTP  = INSTRUMENT TYPE

!        OBINSSP IS CALLED BY SUBROUTINES:

!     METHOD
!     ------

!        THE OBS. INSTRUMENT SPECIFICATIONS ARE STORED AT AN
!     APPROPIRIATE PLACE.


!     EXTERNALS
!     ---------

!        ENDRUN   - ABORT
!        SATEMIS  - SATEM INSTRUMENT SPEC.
!        TOVSLRIS - TOVS LOW RESOLUTION INSTRUMENT SPEC.
!        TOVSHRIS - TOVS HIGH RESOLUTION INSTRUMENT SPEC.

!     MODIFICATIONS
!     -------------


!-----------------------------------------------------------------------


      USE YOMCMHDR , ONLY : NCMITBP  ,NCMITOC  ,NPHFLBP  ,NPHFLOC  ,
     &            NSBI1BP  ,NSBI1OC  ,NSBI2BP  ,NSBI2OC  ,NDK2BP   ,
     &            NDK2OC   ,NDK3BP   ,NDK3OC   ,NDK4BP   ,NDK4OC   ,
     &            NSMI3BP  ,NSMI3OC  ,NSMI2BP  ,NSMI2OC  ,NSMI4BP  ,
     &            NSMI4OC  ,NSMI1BP  ,NSMI1OC  ,NTOAABP  ,NTOAAOC  ,
     &            NTOBBBP  ,NTOBBOC  ,NTOCCBP  ,NTOCCOC  ,NTOVVBP  ,
     &            NTOVVOC  ,NTOWWBP  ,NTOWWOC  ,NTOXXBP  ,NTOXXOC  ,
     &            NTOYYBP  ,NTOYYOC  ,NTOZZBP  ,NTOZZOC
      USE YOMNUMC  , ONLY : NMDI     ,NBITS    ,RADIANS  ,RTT      ,
     &            R2ES     ,R3LES    ,R3IES    ,R4LES    ,R4IES    ,
     &            RTWAT    ,RTICE    ,EPSMAC
      USE YOMINSTP , ONLY : NSYNINTP ,NSHPINTP ,NACFINTP ,NSTBITGO ,
     &            NSTBITME ,NSTBITIN ,NSTBITJA
      USE YOMLIM   , ONLY : NSTBSID1 ,NSTBSID2 ,NSTBSID3 ,NSTBSID4 ,
     &            NSTBSID5
      USE YOMNMCOD , ONLY : NSBI1    ,NSBI2I2
      USE YOMCOCTP , ONLY : NSYNOP   ,NSRSCD   ,NATSCD   ,NAIREP   ,
     &            NSATOB   ,NDRIBU   ,NTEMP    ,NPILOT   ,NSATEM   ,
     &            NSTMCD   ,NSTOVS   ,NGTHRB   ,NGTHR1   ,NGTHR2   ,
     &            NSSMI    ,NPAOB    ,NSCATT   ,NRARAD
      USE YOMIOD   , ONLY : NOUT

#include "implic.h"

!-----------------------------------------------------------------------

#include "stmfun.h"
!*
!-----------------------------------------------------------------------

!        0.             PRESET
!                       ------


!*          0.1         MAP OBS. CODE TYPE INTO SQ. NO. (ALREADY DONE)


!*          0.2         INSTRUMENT TYPE

      KINSTP = NMDI

!*          0.3         LOGICAL SWITCHES

      LLMESAGE = .FALSE.
      LLMESLE1 = .FALSE.
      LLMESLE2 = .FALSE.
!*
!-----------------------------------------------------------------------

!        1.             SYNOP INSTRUMENT SPECIFICATIONS
!                       -------------------------------

      IF(KOBTYP.EQ.NSYNOP)          THEN

!*          1.1         DEFINE INS. TYPE


!*          1.1.1       LAND STATIONS

        IF(KCDTYP.EQ.NSRSCD.OR.
     &   KCDTYP.EQ.NATSCD    )      THEN
          KINSTP  = NSYNINTP

!*          1.1.2       SEA STATIONS (SHIPS)

        ELSE
          KINSTP  = NSHPINTP
        ENDIF

!*          1.2         STORE INS. TYPE


!*          1.2.1       CHECK IF BIT STRUCTURE DEFINED

        IBPINTP = NCMITBP(KOCMAP,KOTMAP)
        IBOINTP = NCMITOC(KOCMAP,KOTMAP)
        IF(IBPINTP.EQ.NMDI.OR.
     &   IBOINTP.EQ.NMDI    )       THEN
          WRITE(NOUT,'(''0ERROR IN SUBROUTINE OBINSSP'')')
          WRITE(NOUT,'('' FOR INS. TYPE'')')
          LLMESAGE = .TRUE.
          LLMESLE1 = .TRUE.
          GO TO 12
        ENDIF

!*          1.2.2       CHECK IF IT CAN BE STORED; IF IT CAN NOT
!                       SET ALL BITS TO 1

        IF(KINSTP.GT.NBITS (IBOINTP))   THEN
          WRITE(NOUT,'('' WARNING IN SUBROUTINE OBINSSP'')')
          WRITE(NOUT,'('' INS. TYPE LONGER THEN NO. OF BITS'',
     &     '' RESERVED'')')
          WRITE(NOUT,'('' INS. TYPE  :'',I10)')   KINSTP
          WRITE(NOUT,'('' NO. OF BITS:'',I10)')   IBOINTP
          LLMESAGE = .TRUE.
          LLMESLE2 = .TRUE.
          KINSPEC  = INSERT(KINSPEC,NBITS (IBOINTP),IBPINTP)
        ELSE
          KINSPEC  = INSERT(KINSPEC,KINSTP,IBPINTP)
        ENDIF  
!*
!-----------------------------------------------------------------------

!        2.             AIREP INSTRUMENT SPECIFICATIONS
!                       -------------------------------

!                       INSTRUMENT SPECIFICATION WORD SHOULD HAVE
!                       THE FORMAT (BIT 0 IS RIGHTMOST BIT, WHEREAS
!                       BIT 31 IS LEFTMOSTBIT):
!                       BITS  0- 9 - INSTRUMENT TYPE
!                            10-19 - PHASE OF THE FLIGHT
!                            20-31 - 0 (RESERVED)

      ELSEIF(KOBTYP.EQ.NAIREP)     THEN

!*          2.1         INST. TYPE

        KINSTP  = NACFINTP

!*          2.1.1       CHECK IF BITS DEFINED

        IBPINTP = NCMITBP(KOCMAP,KOTMAP)
        IBOINTP = NCMITOC(KOCMAP,KOTMAP)
        IF(IBPINTP.EQ.NMDI.OR.
     &   IBOINTP.EQ.NMDI    )       THEN
          WRITE(NOUT,'(''0ERROR IN SUBROUTINE OBINSSP'')')
          WRITE(NOUT,'('' FOR INS. TYPE'')')
          LLMESAGE = .TRUE.
          LLMESLE1 = .TRUE.
          GO TO 12
        ENDIF

!*          2.1.2       CHECK IF IT CAN BE STORED; IF IT CAN NOT
!                       SET ALL BITS TO 1

        IF(KINSTP.GT.NBITS (IBOINTP))   THEN
          WRITE(NOUT,'('' WARNING IN SUBROUTINE OBINSSP'')')
          WRITE(NOUT,'('' INS. TYPE LONGER THEN NO. OF BITS'',
     &     '' RESERVED'')')
          WRITE(NOUT,'('' INS. TYPE  :'',I10)')   KINSTP
          WRITE(NOUT,'('' NO. OF BITS:'',I10)')   IBOINTP
          LLMESAGE = .TRUE.
          LLMESLE2 = .TRUE.
          KINSPEC  = INSERT(KINSPEC,NBITS (IBOINTP),IBPINTP)
        ELSE
          KINSPEC  = INSERT(KINSPEC,KINSTP,IBPINTP)
        ENDIF  

!*          2.2         PHASE OF THE FLIGHT


!*          2.2.1       CHECK IF BITS DEFINED

        IBPPHFL = NPHFLBP(KOCMAP       )
        IBOPHFL = NPHFLOC(KOCMAP       )
        IF(IBPPHFL.EQ.NMDI.OR.
     &   IBOPHFL.EQ.NMDI    )        THEN
          WRITE(NOUT,'(''0ERROR IN SUBROUTINE OBINSSP'')')
          WRITE(NOUT,'('' FOR FLIGHT PHASE'')')
          LLMESAGE = .TRUE.
          LLMESLE1 = .TRUE.
          GO TO 12
        ENDIF

!*          2.2.2       CHECK IF IT CAN BE STORED; IF IT CAN NOT
!                       SET ALL BITS TO 1

        IF(KPHASE.GT.NBITS (IBOPHFL))   THEN
          WRITE(NOUT,'('' WARNING IN SUBROUTINE OBINSSP'')')
          WRITE(NOUT,'('' FLIGHT PHASE LONGER THEN NO. OF BITS'',
     &     '' RESERVED'')')
          WRITE(NOUT,'('' FL. PHASE  :'',I10)')   KPHASE
          WRITE(NOUT,'('' NO. OF BITS:'',I10)')   IBOPHFL
          LLMESAGE = .TRUE.
          LLMESLE2 = .TRUE.
          KINSPEC  = INSERT(KINSPEC,NBITS (IBOPHFL),IBPPHFL)
          KPHASE   = NBITS (IBOPHFL)
        ELSE
          KINSPEC  = INSERT(KINSPEC,KPHASE,IBPPHFL)
        ENDIF  
!*
!-----------------------------------------------------------------------

!        3.             SATOB INSTRUMENT SPECIFICATIONS
!                       -------------------------------

      ELSEIF(KOBTYP.EQ.NSATOB)     THEN

!*          3.0         BIT DEFINITION

        IBPINTP = NCMITBP(KOCMAP,KOTMAP)
        IBOINTP = NCMITOC(KOCMAP,KOTMAP)
        IBPI1   = NSBI1BP(KOCMAP       )
        IBOI1   = NSBI1OC(KOCMAP       )
        IBPI2I2 = NSBI2BP(KOCMAP       )
        IBOI2I2 = NSBI2OC(KOCMAP       )

!*          3.1         FIND OUT INS. TYPE AND I1/I2I2 PARAMETERS
!                       FROM STATION ID

        KINSTP  = NMDI
        I1      = NMDI
        I2I2    = NMDI
        IF(KSTID.NE.NMDI)                  THEN
          IF(KSTID.LT.NSTBSID1)              THEN
            KINSTP = NSTBITME
            I1     = NSBI1  ( 1)
            I2I2   = NSBI2I2( 1)
          ELSEIF(KSTID.LT.NSTBSID2)         THEN
            KINSTP = NSTBITJA
            I1     = NSBI1  ( 2)
            I2I2   = NSBI2I2( 4)
          ELSEIF(KSTID.LT.NSTBSID3)         THEN
            KINSTP = NSTBITGO
            I1     = NSBI1  ( 3)
            I2I2   = NSBI2I2( 3)
          ELSEIF(KSTID.GE.NSTBSID4.AND.
     &     KSTID.LT.NSTBSID5     )    THEN
            KINSTP = NSTBITIN
            I1     = NSBI1  ( 5)
            I2I2   = NSBI2I2( 5)
          ELSE
            WRITE(NOUT,'(''0WARNING IN SUBROUTINE OBINSSP'')')
            WRITE(NOUT,'('' UNKNOWN STATION ID:'',I10)')   KSTID
            WRITE(NOUT,'('' OBS. TYPE         :'',I10)')   KOBTYP
            WRITE(NOUT,'('' CODE TYPE         :'',I10)')   KCDTYP
            WRITE(NOUT,'('' LATITUDE          :'',F10.2)') PLAT
            WRITE(NOUT,'('' LONGITUDE         :'',F10.2)') PLON
            WRITE(NOUT,'('' INS. TYPE/I1/I2I2 SET TO MISSING'')')
          ENDIF
        ENDIF

!*          3.2         STORE INST. TYPE


!*          3.2.1       CHECK IF BIT STRUCTURE DEFINED

        IF(IBPINTP.EQ.NMDI.OR.
     &   IBOINTP.EQ.NMDI    )        THEN
          WRITE(NOUT,'(''0ERROR IN SUBROUTINE OBINSSP'')')
          WRITE(NOUT,'('' FOR INS. TYPE'')')
          LLMESAGE = .TRUE.
          LLMESLE1 = .TRUE.
          GO TO 12
        ENDIF

!*          3.2.2       CHECK IF IT CAN BE STORED; IF IT CAN NOT
!                       SET ALL BITS TO 1

        IF(KINSTP.GT.NBITS (IBOINTP))   THEN
          IF(KSTID.NE.NMDI)                  THEN
            WRITE(NOUT,'('' WARNING IN SUBROUTINE OBINSSP'')')
            WRITE(NOUT,'('' INS. TYPE LONGER THEN NO. OF BITS'',
     &       '' RESERVED'')')
            WRITE(NOUT,'('' INS. TYPE  :'',I10)')   KINSTP
            WRITE(NOUT,'('' NO. OF BITS:'',I10)')   IBOINTP
            LLMESAGE = .TRUE.
            LLMESLE2 = .TRUE.
          ENDIF
          KINSPEC  = INSERT(KINSPEC,NBITS (IBOINTP),IBPINTP)
        ELSE
          KINSPEC  = INSERT(KINSPEC,KINSTP,IBPINTP)
        ENDIF  

!*          3.3         STORE I1 PARAMETER


!*          3.3.1       CHECK IF BITS DEFINED

        IF(IBPI1  .EQ.NMDI.OR.
     &   IBOI1  .EQ.NMDI    )        THEN
          WRITE(NOUT,'(''0ERROR IN SUBROUTINE OBINSSP'')')
          WRITE(NOUT,'('' FOR I1 PARAM.'')')
          LLMESAGE = .TRUE.
          LLMESLE1 = .TRUE.
          GO TO 12
        ENDIF

!*          3.3.2       CHECK IF IT CAN BE STORED; IF IT CAN NOT
!                       SET ALL BITS TO 1

        IF(I1    .GT.NBITS (IBOI1  ))   THEN
          IF(KSTID.NE.NMDI)                  THEN
            WRITE(NOUT,'('' WARNING IN SUBROUTINE OBINSSP'')')
            WRITE(NOUT,'('' I1 PARAM. LONGER THEN NO. OF BITS'',
     &       '' RESERVED'')')
            WRITE(NOUT,'('' I1         :'',I10)')   I1
            WRITE(NOUT,'('' NO. OF BITS:'',I10)')   IBOI1
            LLMESAGE = .TRUE.
            LLMESLE2 = .TRUE.
          ENDIF
          KINSPEC  = INSERT(KINSPEC,NBITS (IBOI1  ),IBPI1  )
        ELSE
          KINSPEC  = INSERT(KINSPEC,I1,IBPI1  )
        ENDIF  

!*          3.4         STORE I2I2 PARAMETER


!*          3.4.1       CHECK IF BIT STRUCTURE DEFINED

        IF(IBPI2I2.EQ.NMDI.OR.
     &   IBOI2I2.EQ.NMDI    )        THEN
          WRITE(NOUT,'(''0ERROR IN SUBROUTINE OBINSSP'')')
          WRITE(NOUT,'('' FOR I2I2 PARAM.'')')
          LLMESAGE = .TRUE.
          LLMESLE1 = .TRUE.
          GO TO 12
        ENDIF

!*          3.4.2       CHECK IF IT CAN BE STORED; IF IT CAN NOT
!                       SET ALL BITS TO 1

        IF(I2I2  .GT.NBITS (IBOI2I2))   THEN
          IF(KSTID.NE.NMDI)                  THEN
            WRITE(NOUT,'('' WARNING IN SUBROUTINE OBINSSP'')')
            WRITE(NOUT,'('' I2I2 PARAM. LONGER THEN NO. OF BITS'',
     &       '' RESERVED'')')
            WRITE(NOUT,'('' I2I2       :'',I10)')   I2I2
            WRITE(NOUT,'('' NO. OF BITS:'',I10)')   IBOI2I2
            LLMESAGE = .TRUE.
            LLMESLE2 = .TRUE.
          ENDIF
          KINSPEC  = INSERT(KINSPEC,NBITS (IBOI2I2),IBPI2I2)
        ELSE
          KINSPEC  = INSERT(KINSPEC,I2I2,IBPI2I2)
        ENDIF  
!*
!-----------------------------------------------------------------------

!        4.             DRIBU INSTRUMENT SPECIFICATIONS
!                       -------------------------------

      ELSEIF(KOBTYP.EQ.NDRIBU)     THEN

!*          4.0         BIT DEFINITION

        IBPINTP = NCMITBP(KOCMAP,KOTMAP)
        IBOINTP = NCMITOC(KOCMAP,KOTMAP)
        IBPK2   = NDK2BP (KOCMAP       )
        IBOK2   = NDK2OC (KOCMAP       )
        IBPK3   = NDK3BP (KOCMAP       )
        IBOK3   = NDK3OC (KOCMAP       )
        IBPK4   = NDK4BP (KOCMAP       )
        IBOK4   = NDK4OC (KOCMAP       )

!*          4.1         FIND OUT INS. TYPE AND K2/K3/K4 PARAMETERS
!                       (NONE ARE DEFINED)

        IK2     = NMDI
        IK3     = NMDI
        IK4     = NMDI

!*          4.2         STORE INST. TYPE


!*          4.2.1       CHECK IF BITS DEFINED

        IF(IBPINTP.EQ.NMDI.OR.
     &   IBOINTP.EQ.NMDI     )        THEN
          WRITE(NOUT,'(''0ERROR IN SUBROUTINE OBINSSP'')')
          WRITE(NOUT,'('' FOR INS. TYPE'')')
          LLMESAGE = .TRUE.
          LLMESLE1 = .TRUE.
          GO TO 12
        ENDIF

!*          4.2.2       CHECK IF IT CAN BE STORED; IF IT CAN NOT
!                       SET ALL BITS TO 1

        IF(KINSTP.GT.NBITS (IBOINTP))   THEN
          IF(KINSTP.NE.NMDI)              THEN
            WRITE(NOUT,'('' WARNING IN SUBROUTINE OBINSSP'')')
            WRITE(NOUT,'('' INS. TYPE LONGER THEN NO. OF BITS'',
     &       '' RESERVED'')')
            WRITE(NOUT,'('' INS. TYPE  :'',I10)')   KINSTP
            WRITE(NOUT,'('' NO. OF BITS:'',I10)')   IBOINTP
            LLMESAGE = .TRUE.
            LLMESLE2 = .TRUE.
          ENDIF
          KINSPEC  = INSERT(KINSPEC,NBITS (IBOINTP),IBPINTP)
        ELSE
          KINSPEC  = INSERT(KINSPEC,KINSTP,IBPINTP)
        ENDIF  

!*          4.3         STORE K2 PARAMETER


!*          4.3.1       CHECK IF BITS DEFINED

        IF(IBPK2  .EQ.NMDI.OR.
     &   IBOK2  .EQ.NMDI    )        THEN
          WRITE(NOUT,'(''0ERROR IN SUBROUTINE OBINSSP'')')
          WRITE(NOUT,'('' FOR K2 PARAM.'')')
          LLMESAGE = .TRUE.
          LLMESLE1 = .TRUE.
          GO TO 12
        ENDIF

!*          4.3.2       CHECK IF IT CAN BE STORED; IF IT CAN NOT
!                       SET ALL BITS TO 1

        IF(IK2   .GT.NBITS (IBOK2  ))   THEN
          IF(IK2.NE.NMDI)                 THEN
            WRITE(NOUT,'('' WARNING IN SUBROUTINE OBINSSP'')')
            WRITE(NOUT,'('' K2 PARAM. LONGER THEN NO. OF BITS'',
     &       '' RESERVED'')')
            WRITE(NOUT,'('' K2         :'',I10)')   IK2
            WRITE(NOUT,'('' NO. OF BITS:'',I10)')   IBOK2
            LLMESAGE = .TRUE.
            LLMESLE2 = .TRUE.
          ENDIF
          KINSPEC  = INSERT(KINSPEC,NBITS (IBOK2  ),IBPK2  )
        ELSE
          KINSPEC  = INSERT(KINSPEC,IK2,IBPK2  )
        ENDIF  

!*          4.4         STORE K3 PARAMETER


!*          4.4.1       CHECK IF BITS DEFINED

        IF(IBPK3  .EQ.NMDI.OR.
     &   IBOK3  .EQ.NMDI    )        THEN
          WRITE(NOUT,'(''0ERROR IN SUBROUTINE OBINSSP'')')
          WRITE(NOUT,'('' FOR K3 PARAM.'')')
          LLMESAGE = .TRUE.
          LLMESLE1 = .TRUE.
          GO TO 12
        ENDIF

!*          4.4.2       CHECK IF IT CAN BE STORED; IF IT CAN NOT
!                       SET ALL BITS TO 1

        IF(IK3   .GT.NBITS (IBOK3  ))   THEN
          IF(IK3.NE.NMDI)                 THEN
            WRITE(NOUT,'('' WARNING IN SUBROUTINE OBINSSP'')')
            WRITE(NOUT,'('' K3 PARAM. LONGER THEN NO. OF BITS'',
     &       '' RESERVED'')')
            WRITE(NOUT,'('' K3         :'',I10)')   IK3
            WRITE(NOUT,'('' NO. OF BITS:'',I10)')   IBOK3
            LLMESAGE = .TRUE.
            LLMESLE2 = .TRUE.
          ENDIF  
          KINSPEC  = INSERT(KINSPEC,NBITS (IBOK3  ),IBPK3  )
        ELSE
          KINSPEC  = INSERT(KINSPEC,IK3,IBPK3  )
        ENDIF  

!*          4.5         STORE K4 PARAMETER


!*          4.5.1       CHECK IF BITS DEFINED

        IF(IBPK4  .EQ.NMDI.OR.
     &   IBOK4  .EQ.NMDI    )        THEN
          WRITE(NOUT,'(''0ERROR IN SUBROUTINE OBINSSP'')')
          WRITE(NOUT,'('' FOR K4 PARAM.'')')
          LLMESAGE = .TRUE.
          LLMESLE1 = .TRUE.
          GO TO 12
        ENDIF

!*          4.5.2       CHECK IF IT CAN BE STORED; IF IT CAN NOT
!                       SET ALL BITS TO 1

        IF(IK4   .GT.NBITS (IBOK4  ))   THEN
          IF(IK3.NE.NMDI)                 THEN
            WRITE(NOUT,'('' WARNING IN SUBROUTINE OBINSSP'')')
            WRITE(NOUT,'('' K4 PARAM. LONGER THEN NO. OF BITS'',
     &       '' RESERVED'')')
            WRITE(NOUT,'('' K4         :'',I10)')   IK4
            WRITE(NOUT,'('' NO. OF BITS:'',I10)')   IBOK4
            LLMESAGE = .TRUE.
            LLMESLE2 = .TRUE.
          ENDIF
          KINSPEC  = INSERT(KINSPEC,NBITS (IBOK4  ),IBPK4  )
        ELSE
          KINSPEC  = INSERT(KINSPEC,IK4,IBPK4  )
        ENDIF  
!*
!-----------------------------------------------------------------------

!        5.             TEMP INSTRUMENT SPECIFICATIONS
!                       ------------------------------

      ELSEIF(KOBTYP.EQ.NTEMP )     THEN

!*          5.1         INST. TYPE


!*          5.1.1       CHECK IF BIT STRUCTURE DEFINED

        IBPINTP = NCMITBP(KOCMAP,KOTMAP)
        IBOINTP = NCMITOC(KOCMAP,KOTMAP)
        IF(IBPINTP.EQ.NMDI.OR.
     &   IBOINTP.EQ.NMDI    )        THEN
          WRITE(NOUT,'(''0ERROR IN SUBROUTINE OBINSSP'')')
          WRITE(NOUT,'('' FOR INS. TYPE'')')
          LLMESAGE = .TRUE.
          LLMESLE1 = .TRUE.
          GO TO 12
        ENDIF

!*          5.1.2       CHECK IF IT CAN BE STORED; IF IT CAN NOT
!                       SET ALL BITS TO 1

        IF(KINSTP.GT.NBITS (IBOINTP))   THEN
          IF(KINSTP.NE.NMDI)              THEN
            WRITE(NOUT,'('' WARNING IN SUBROUTINE OBINSSP'')')
            WRITE(NOUT,'('' INS. TYPE LONGER THEN NO. OF BITS'',
     &       '' RESERVED'')')
            WRITE(NOUT,'('' INS. TYPE  :'',I10)')   KINSTP
            WRITE(NOUT,'('' NO. OF BITS:'',I10)')   IBOINTP
            LLMESAGE = .TRUE.
            LLMESLE2 = .TRUE.
          ENDIF  
          KINSPEC  = INSERT(KINSPEC,NBITS (IBOINTP),IBPINTP)
        ELSE
          KINSPEC  = INSERT(KINSPEC,KINSTP,IBPINTP)
        ENDIF  
!*
!-----------------------------------------------------------------------

!        6.             PILOT INSTRUMENT SPECIFICATIONS
!                       -------------------------------

      ELSEIF(KOBTYP.EQ.NPILOT)     THEN

!*          6.1         INST. TYPE


!*          6.1.1       CHECK IF BIT STRUCTURE DEFINED

        IBPINTP = NCMITBP(KOCMAP,KOTMAP)
        IBOINTP = NCMITOC(KOCMAP,KOTMAP)
        IF(IBPINTP.EQ.NMDI.OR.
     &   IBOINTP.EQ.NMDI    )        THEN
          WRITE(NOUT,'(''0ERROR IN SUBROUTINE OBINSSP'')')
          WRITE(NOUT,'('' FOR INS. TYPE'')')
          LLMESAGE = .TRUE.
          LLMESLE1 = .TRUE.
          GO TO 12
        ENDIF

!*          6.1.2       CHECK IF IT CAN BE STORED; IF IT CAN NOT
!                       SET ALL BITS TO 1

        IF(KINSTP.GT.NBITS (IBOINTP))   THEN
          IF(KINSTP.NE.NMDI)              THEN
            WRITE(NOUT,'('' WARNING IN SUBROUTINE OBINSSP'')')
            WRITE(NOUT,'('' INS. TYPE LONGER THEN NO. OF BITS'',
     &       '' RESERVED'')')
            WRITE(NOUT,'('' INS. TYPE  :'',I10)')   KINSTP
            WRITE(NOUT,'('' NO. OF BITS:'',I10)')   IBOINTP
            LLMESAGE = .TRUE.
            LLMESLE2 = .TRUE.
          ENDIF
          KINSPEC  = INSERT(KINSPEC,NBITS (IBOINTP),IBPINTP)
        ELSE
          KINSPEC  = INSERT(KINSPEC,KINSTP,IBPINTP)
        ENDIF  

!*          6.2         A4 PARAMETER

!*
!-----------------------------------------------------------------------

!        7.             SATEM INSTRUMENT SPECIFICATIONS
!                       -------------------------------

      ELSEIF(KOBTYP.EQ.NSATEM)     THEN

!*          7.1         SATEM/LOW RES. TOVS

        IF(KCDTYP.EQ.NSTMCD)          THEN
          II3   = NMDI
          II4   = NMDI
          II2I2 = NMDI
          II1   = NMDI
          IIS   = NMDI
          CALL SATEMIS(KBCDTYP,KINS,KDPT,KSTID,
     &     II3,II4,II2I2,II1,IIS   )

!*          7.1.1       INST. TYPE

          KINSTP  = IIS

!*          7.1.1.1     CHECK IF BIT STRUCTURE DEFINED

          IBPINTP = NCMITBP(KOCMAP,KOTMAP)
          IBOINTP = NCMITOC(KOCMAP,KOTMAP)
          IF(IBPINTP.EQ.NMDI.OR.
     &     IBOINTP.EQ.NMDI    )        THEN
            WRITE(NOUT,'(''0ERROR IN SUBROUTINE OBINSSP'')')
            WRITE(NOUT,'('' FOR INS. TYPE'')')
            LLMESAGE = .TRUE.
            LLMESLE1 = .TRUE.
            GO TO 12
          ENDIF

!*          7.1.1.2     CHECK IF IT CAN BE STORED; IF IT CAN NOT
!                       SET ALL BITS TO 1

          IF(KINSTP.GT.NBITS (IBOINTP))   THEN
            IF(KINSTP.NE.NMDI)              THEN
              WRITE(NOUT,'('' WARNING IN SUBROUTINE OBINSSP'')')
              WRITE(NOUT,'('' INS. TYPE LONGER THEN NO. OF BITS'',
     &         '' RESERVED'')')
              WRITE(NOUT,'('' INS. TYPE  :'',I10)')   KINSTP
              WRITE(NOUT,'('' NO. OF BITS:'',I10)')   IBOINTP
              LLMESAGE = .TRUE.
              LLMESLE2 = .TRUE.
            ENDIF  
            KINSPEC  = INSERT(KINSPEC,NBITS (IBOINTP),IBPINTP)
          ELSE
            KINSPEC  = INSERT(KINSPEC,KINSTP,IBPINTP)
          ENDIF  

!*          7.1.2       I3 PARAMETER


!*          7.1.2.1     CHECK IF BIT STRUCTURE DEFINED

          II3BP   = NSMI3BP(KOCMAP       )
          II3BO   = NSMI3OC(KOCMAP       )
          IF(II3BP  .EQ.NMDI.OR.
     &     II3BO  .EQ.NMDI    )        THEN
            WRITE(NOUT,'(''0ERROR IN SUBROUTINE OBINSSP'')')
            WRITE(NOUT,'('' FOR I3 PARAM.'')')
            LLMESAGE = .TRUE.
            LLMESLE1 = .TRUE.
            GO TO 12
          ENDIF

!*          7.1.2.2     CHECK IF IT CAN BE STORED; IF IT CAN NOT
!                       SET ALL BITS TO 1

          IF(II3   .GT.NBITS (II3BO  ))   THEN
            IF(II3.NE.NMDI)                 THEN
              WRITE(NOUT,'('' WARNING IN SUBROUTINE OBINSSP'')')
              WRITE(NOUT,'('' I3 PARAM. LONGER THEN NO. OF BITS'',
     &         '' RESERVED'')')
              WRITE(NOUT,'('' I3         :'',I10)')   II3
              WRITE(NOUT,'('' NO. OF BITS:'',I10)')   II3BO
              LLMESAGE = .TRUE.
              LLMESLE2 = .TRUE.
            ENDIF
            KINSPEC  = INSERT(KINSPEC,NBITS (II3BO  ),II3BP  )
          ELSE
            KINSPEC  = INSERT(KINSPEC,II3   ,II3BP  )
          ENDIF  

!*          7.1.3       I4 PARAMETER


!*          7.1.3.1     CHECK IF BIT STRUCTURE DEFINED

          II4BP   = NSMI4BP(KOCMAP       )
          II4BO   = NSMI4OC(KOCMAP       )
          IF(II4BP  .EQ.NMDI.OR.
     &     II4BO  .EQ.NMDI    )        THEN
            WRITE(NOUT,'(''0ERROR IN SUBROUTINE OBINSSP'')')
            WRITE(NOUT,'('' FOR I4 PARAM.'')')
            LLMESAGE = .TRUE.
            LLMESLE1 = .TRUE.
            GO TO 12
          ENDIF

!*          7.1.3.2     CHECK IF IT CAN BE STORED; IF IT CAN NOT
!                       SET ALL BITS TO 1

          IF(II4   .GT.NBITS (II4BO  ))   THEN
            IF(II4.NE.NMDI)                 THEN
              WRITE(NOUT,'('' WARNING IN SUBROUTINE OBINSSP'')')
              WRITE(NOUT,'('' I4 PARAM. LONGER THEN NO. OF BITS'',
     &         '' RESERVED'')')
              WRITE(NOUT,'('' I4         :'',I10)')   II4
              WRITE(NOUT,'('' NO. OF BITS:'',I10)')   II4BO
              LLMESAGE = .TRUE.
              LLMESLE2 = .TRUE.
            ENDIF  
            KINSPEC  = INSERT(KINSPEC,NBITS (II4BO  ),II4BP  )
          ELSE
            KINSPEC  = INSERT(KINSPEC,II4   ,II4BP  )
          ENDIF  

!*          7.1.4       I2I2 PARAMETER


!*          7.1.4.1     CHECK IF BIT STRUCTURE DEFINED

          II2I2BP   = NSMI2BP(KOCMAP       )
          II2I2BO   = NSMI2OC(KOCMAP       )
          IF(II2I2BP.EQ.NMDI.OR.
     &     II2I2BO.EQ.NMDI    )        THEN
            WRITE(NOUT,'(''0ERROR IN SUBROUTINE OBINSSP'')')
            WRITE(NOUT,'('' FOR I2I2 PARAM.'')')
            LLMESAGE = .TRUE.
            LLMESLE1 = .TRUE.
            GO TO 12
          ENDIF

!*          7.1.4.2     CHECK IF IT CAN BE STORED; IF IT CAN NOT
!                       SET ALL BITS TO 1

          IF(II2I2 .GT.NBITS (II2I2BO))   THEN
            IF(II2I2.NE.NMDI)               THEN
              WRITE(NOUT,'('' WARNING IN SUBROUTINE OBINSSP'')')
              WRITE(NOUT,'('' I2I2 PARAM. LONGER THEN NO. OF BITS'',
     &         '' RESERVED'')')
              WRITE(NOUT,'('' I2I2       :'',I10)')   II2I2
              WRITE(NOUT,'('' NO. OF BITS:'',I10)')   II2I2BO
              LLMESAGE = .TRUE.
              LLMESLE2 = .TRUE.
            ENDIF
            KINSPEC  = INSERT(KINSPEC,NBITS (II2I2BO),II2I2BP)
          ELSE
            KINSPEC  = INSERT(KINSPEC,II2I2 ,II2I2BP)
          ENDIF  

!*          7.1.5       I1 PARAMETER


!*          7.1.5.1     CHECK IF BIT STRUCTURE DEFINED

          II1BP   = NSMI1BP(KOCMAP       )
          II1BO   = NSMI1OC(KOCMAP       )
          IF(II1BP  .EQ.NMDI.OR.
     &     II1BO  .EQ.NMDI    )        THEN
            WRITE(NOUT,'(''0ERROR IN SUBROUTINE OBINSSP'')')
            WRITE(NOUT,'('' FOR I1 PARAM.'')')
            LLMESAGE = .TRUE.
            LLMESLE1 = .TRUE.
            GO TO 12
          ENDIF

!*          7.1.5.2     CHECK IF IT CAN BE STORED; IF IT CAN NOT
!                       SET ALL BITS TO 1

          IF(II1   .GT.NBITS (II1BO  ))   THEN
            IF(II1.NE.NMDI)                 THEN
              WRITE(NOUT,'('' WARNING IN SUBROUTINE OBINSSP'')')
              WRITE(NOUT,'('' I1 PARAM. LONGER THEN NO. OF BITS'',
     &         '' RESERVED'')')
              WRITE(NOUT,'('' I1         :'',I10)')   II1
              WRITE(NOUT,'('' NO. OF BITS:'',I10)')   II1BO
              LLMESAGE = .TRUE.
              LLMESLE2 = .TRUE.
            ENDIF
            KINSPEC  = INSERT(KINSPEC,NBITS (II1BO  ),II1BP  )
          ELSE
            KINSPEC  = INSERT(KINSPEC,II1   ,II1BP  )
          ENDIF  

!*          7.2         LOW RESOLUTION TOVS

        ELSEIF(KCDTYP.EQ.NSTOVS)     THEN
          IA = NMDI
          IB = NMDI
          IC = NMDI
          IV = NMDI
          IW = NMDI
          IX = NMDI
          IY = NMDI
          IZ = NMDI
          CALL TOVSLRIS(KBCDTYP,KINS,KDPT,KSTID,
     &     IA,IB,IC,IV,IW,IX,IY,IZ )

!*          7.2.1       INST. TYPE


!*          7.2.1.1     CHECK IF BIT STRUCTURE DEFINED

          IBPINTP = NCMITBP(KOCMAP,KOTMAP)
          IBOINTP = NCMITOC(KOCMAP,KOTMAP)
          IF(IBPINTP.EQ.NMDI.OR.
     &     IBOINTP.EQ.NMDI    )        THEN
            WRITE(NOUT,'(''0ERROR IN SUBROUTINE OBINSSP'')')
            WRITE(NOUT,'('' FOR INS. TYPE'')')
            LLMESAGE = .TRUE.
            LLMESLE1 = .TRUE.
            GO TO 12
          ENDIF

!*          7.2.1.2     CHECK IF IT CAN BE STORED; IF IT CAN NOT
!                       SET ALL BITS TO 1

          IF(KINSTP.GT.NBITS (IBOINTP))   THEN
            IF(KINSTP.NE.NMDI)              THEN
              WRITE(NOUT,'('' WARNING IN SUBROUTINE OBINSSP'')')
              WRITE(NOUT,'('' INS. TYPE LONGER THEN NO. OF BITS'',
     &         '' RESERVED'')')
              WRITE(NOUT,'('' INS. TYPE  :'',I10)')   KINSTP
              WRITE(NOUT,'('' NO. OF BITS:'',I10)')   IBOINTP
              LLMESAGE = .TRUE.
              LLMESLE2 = .TRUE.
            ENDIF
            KINSPEC  = INSERT(KINSPEC,NBITS (IBOINTP),IBPINTP)
          ELSE
            KINSPEC  = INSERT(KINSPEC,KINSTP,IBPINTP)
          ENDIF  

!*          7.2.2       A PARAMETER


!*          7.2.2.1     CHECK IF BIT STRUCTURE DEFINED

          IABP   = NTOAABP(KOCMAP       )
          IABO   = NTOAAOC(KOCMAP       )
          IF(IABP  .EQ.NMDI.OR.
     &     IABO  .EQ.NMDI    )        THEN
            WRITE(NOUT,'(''0ERROR IN SUBROUTINE OBINSSP'')')
            WRITE(NOUT,'('' FOR A PARAM.'')')
            LLMESAGE = .TRUE.
            LLMESLE1 = .TRUE.
            GO TO 12
          ENDIF

!*          7.2.2.2     CHECK IF IT CAN BE STORED; IF IT CAN NOT
!                       SET ALL BITS TO 1

          IF(IA   .GT.NBITS (IABO  ))   THEN
            IF(IA.NE.NMDI)                THEN
              WRITE(NOUT,'('' WARNING IN SUBROUTINE OBINSSP'')')
              WRITE(NOUT,'('' A PARAM. LONGER THEN NO. OF BITS'',
     &         '' RESERVED'')')
              WRITE(NOUT,'('' A          :'',I10)')   IA
              WRITE(NOUT,'('' NO. OF BITS:'',I10)')   IABO
              LLMESAGE = .TRUE.
              LLMESLE2 = .TRUE.
            ENDIF
            KINSPEC  = INSERT(KINSPEC,NBITS (IABO   ),IABP   )
          ELSE
            KINSPEC  = INSERT(KINSPEC,IA    ,IABP   )
          ENDIF  

!*          7.2.3       B PARAMETER


!*          7.2.3.1     CHECK IF BIT STRUCTURE DEFINED

          IBBP   = NTOBBBP(KOCMAP       )
          IBBO   = NTOBBOC(KOCMAP       )
          IF(IBBP  .EQ.NMDI.OR.
     &     IBBO  .EQ.NMDI    )        THEN
            WRITE(NOUT,'(''0ERROR IN SUBROUTINE OBINSSP'')')
            WRITE(NOUT,'('' FOR B PARAM.'')')
            LLMESAGE = .TRUE.
            LLMESLE1 = .TRUE.
            GO TO 12
          ENDIF

!*          7.2.3.2     CHECK IF IT CAN BE STORED; IF IT CAN NOT
!                       SET ALL BITS TO 1

          IF(IB   .GT.NBITS (IBBO  ))   THEN
            IF(IB.NE.NMDI)                THEN
              WRITE(NOUT,'('' WARNING IN SUBROUTINE OBINSSP'')')
              WRITE(NOUT,'('' B PARAM. LONGER THEN NO. OF BITS'',
     &         '' RESERVED'')')
              WRITE(NOUT,'('' B          :'',I10)')   IB
              WRITE(NOUT,'('' NO. OF BITS:'',I10)')   IBBO
              LLMESAGE = .TRUE.
              LLMESLE2 = .TRUE.
            ENDIF
            KINSPEC  = INSERT(KINSPEC,NBITS (IBBO   ),IBBP   )
          ELSE
            KINSPEC  = INSERT(KINSPEC,IB    ,IBBP   )
          ENDIF  

!*          7.2.4       C PARAMETER


!*          7.2.4.1     CHECK IF BIT STRUCTURE DEFINED

          ICBP      = NTOCCBP(KOCMAP       )
          ICBO      = NTOCCOC(KOCMAP       )
          IF(ICBP   .EQ.NMDI.OR.
     &     ICBO   .EQ.NMDI    )        THEN
            WRITE(NOUT,'(''0ERROR IN SUBROUTINE OBINSSP'')')
            WRITE(NOUT,'('' FOR C PARAM.'')')
            LLMESAGE = .TRUE.
            LLMESLE1 = .TRUE.
            GO TO 12
          ENDIF

!*          7.2.4.2     CHECK IF IT CAN BE STORED; IF IT CAN NOT
!                       SET ALL BITS TO 1

          IF(IC    .GT.NBITS (ICBO   ))   THEN
            IF(IC.NE.NMDI)                  THEN
              WRITE(NOUT,'('' WARNING IN SUBROUTINE OBINSSP'')')
              WRITE(NOUT,'('' IC PARAM. LONGER THEN NO. OF BITS'',
     &         '' RESERVED'')')
              WRITE(NOUT,'('' IC         :'',I10)')   IC
              WRITE(NOUT,'('' NO. OF BITS:'',I10)')   ICBO
              LLMESAGE = .TRUE.
              LLMESLE2 = .TRUE.
            ENDIF
            KINSPEC  = INSERT(KINSPEC,NBITS (ICBO   ),ICBP   )
          ELSE
            KINSPEC  = INSERT(KINSPEC,IC    ,ICBP   )
          ENDIF  

!*          7.2.5       V PARAMETER


!*          7.2.5.1     CHECK IF BIT STRUCTURE DEFINED

          IVBP    = NTOVVBP(KOCMAP       )
          IVBO    = NTOVVOC(KOCMAP       )
          IF(IVBP   .EQ.NMDI.OR.
     &     IVBO   .EQ.NMDI    )        THEN
            WRITE(NOUT,'(''0ERROR IN SUBROUTINE OBINSSP'')')
            WRITE(NOUT,'('' FOR V PARAM.'')')
            LLMESAGE = .TRUE.
            LLMESLE1 = .TRUE.
            GO TO 12
          ENDIF

!*          7.2.5.2     CHECK IF IT CAN BE STORED; IF IT CAN NOT
!                       SET ALL BITS TO 1

          IF(IV    .GT.NBITS (IVBO   ))   THEN
            IF(IV.NE.NMDI)                  THEN
              WRITE(NOUT,'('' WARNING IN SUBROUTINE OBINSSP'')')
              WRITE(NOUT,'('' V PARAM. LONGER THEN NO. OF BITS'',
     &         '' RESERVED'')')
              WRITE(NOUT,'('' V          :'',I10)')   IV
              WRITE(NOUT,'('' NO. OF BITS:'',I10)')   IVBO
              LLMESAGE = .TRUE.
              LLMESLE2 = .TRUE.
            ENDIF
            KINSPEC  = INSERT(KINSPEC,NBITS (IVBO   ),IVBP   )
          ELSE
            KINSPEC  = INSERT(KINSPEC,IV    ,IVBP   )
          ENDIF  

!*          7.2.6       W PARAMETER


!*          7.2.6.1     CHECK IF BIT STRUCTURE DEFINED

          IWBP    = NTOWWBP(KOCMAP       )
          IWBO    = NTOWWOC(KOCMAP       )
          IF(IWBP   .EQ.NMDI.OR.
     &     IWBO   .EQ.NMDI    )        THEN
            WRITE(NOUT,'(''0ERROR IN SUBROUTINE OBINSSP'')')
            WRITE(NOUT,'('' FOR W PARAM.'')')
            LLMESAGE = .TRUE.
            LLMESLE1 = .TRUE.
            GO TO 12
          ENDIF

!*          7.2.6.2     CHECK IF IT CAN BE STORED; IF IT CAN NOT
!                       SET ALL BITS TO 1

          IF(IW    .GT.NBITS (IWBO   ))   THEN
            IF(IW.NE.NMDI)                  THEN
              WRITE(NOUT,'('' WARNING IN SUBROUTINE OBINSSP'')')
              WRITE(NOUT,'('' W PARAM. LONGER THEN NO. OF BITS'',
     &         '' RESERVED'')')
              WRITE(NOUT,'('' W          :'',I10)')   IW
              WRITE(NOUT,'('' NO. OF BITS:'',I10)')   IWBO
              LLMESAGE = .TRUE.
              LLMESLE2 = .TRUE.
            ENDIF
            KINSPEC  = INSERT(KINSPEC,NBITS (IWBO   ),IWBP   )
          ELSE
            KINSPEC  = INSERT(KINSPEC,IW    ,IWBP   )
          ENDIF  

!*          7.2.7       X PARAMETER


!*          7.2.7.1     CHECK IF BIT STRUCTURE DEFINED

          IXBP    = NTOXXBP(KOCMAP       )
          IXBO    = NTOXXOC(KOCMAP       )
          IF(IXBP   .EQ.NMDI.OR.
     &     IXBO   .EQ.NMDI    )        THEN
            WRITE(NOUT,'(''0ERROR IN SUBROUTINE OBINSSP'')')
            WRITE(NOUT,'('' FOR X PARAM.'')')
            LLMESAGE = .TRUE.
            LLMESLE1 = .TRUE.
            GO TO 12
          ENDIF

!*          7.2.7.2     CHECK IF IT CAN BE STORED; IF IT CAN NOT
!                       SET ALL BITS TO 1

          IF(IX    .GT.NBITS (IXBO   ))   THEN
            IF(IX.NE.NMDI)                  THEN
              WRITE(NOUT,'('' WARNING IN SUBROUTINE OBINSSP'')')
              WRITE(NOUT,'('' X PARAM. LONGER THEN NO. OF BITS'',
     &         '' RESERVED'')')
              WRITE(NOUT,'('' X          :'',I10)')   IX
              WRITE(NOUT,'('' NO. OF BITS:'',I10)')   IXBO
              LLMESAGE = .TRUE.
              LLMESLE2 = .TRUE.
            ENDIF
            KINSPEC  = INSERT(KINSPEC,NBITS (IXBO   ),IXBP   )
          ELSE
            KINSPEC  = INSERT(KINSPEC,IX    ,IXBP   )
          ENDIF  

!*          7.2.8       Y PARAMETER


!*          7.2.8.1     CHECK IF BIT STRUCTURE DEFINED

          IYBP    = NTOYYBP(KOCMAP       )
          IYBO    = NTOYYOC(KOCMAP       )
          IF(IYBP   .EQ.NMDI.OR.
     &     IYBO   .EQ.NMDI    )        THEN
            WRITE(NOUT,'(''0ERROR IN SUBROUTINE OBINSSP'')')
            WRITE(NOUT,'('' FOR Y PARAM.'')')
            LLMESAGE = .TRUE.
            LLMESLE1 = .TRUE.
            GO TO 12
          ENDIF

!*          7.2.8.2     CHECK IF IT CAN BE STORED; IF IT CAN NOT
!                       SET ALL BITS TO 1

          IF(IY    .GT.NBITS (IYBO   ))   THEN
            IF(IY.NE.NMDI)                  THEN
              WRITE(NOUT,'('' WARNING IN SUBROUTINE OBINSSP'')')
              WRITE(NOUT,'('' Y PARAM. LONGER THEN NO. OF BITS'',
     &         '' RESERVED'')')
              WRITE(NOUT,'('' Y          :'',I10)')   IY
              WRITE(NOUT,'('' NO. OF BITS:'',I10)')   IYBO
              LLMESAGE = .TRUE.
              LLMESLE2 = .TRUE.
            ENDIF
            KINSPEC  = INSERT(KINSPEC,NBITS (IYBO   ),IYBP   )
          ELSE
            KINSPEC  = INSERT(KINSPEC,IY    ,IYBP   )
          ENDIF  

!*          7.2.9       Z PARAMETER


!*          7.2.9.1     CHECK IF BIT STRUCTURE DEFINED

          IZBP    = NTOZZBP(KOCMAP       )
          IZBO    = NTOZZOC(KOCMAP       )
          IF(IZBP   .EQ.NMDI.OR.
     &     IZBO   .EQ.NMDI    )        THEN
            WRITE(NOUT,'(''0ERROR IN SUBROUTINE OBINSSP'')')
            WRITE(NOUT,'('' FOR Z PARAM.'')')
            LLMESAGE = .TRUE.
            LLMESLE1 = .TRUE.
            GO TO 12
          ENDIF

!*          7.2.9.2     CHECK IF IT CAN BE STORED; IF IT CAN NOT
!                       SET ALL BITS TO 1

          IF(IZ    .GT.NBITS (IZBO   ))   THEN
            IF(IZ.NE.NMDI)                  THEN
              WRITE(NOUT,'('' WARNING IN SUBROUTINE OBINSSP'')')
              WRITE(NOUT,'('' Z PARAM. LONGER THEN NO. OF BITS'',
     &         '' RESERVED'')')
              WRITE(NOUT,'('' Z          :'',I10)')   IZ
              WRITE(NOUT,'('' NO. OF BITS:'',I10)')   IZBO
              LLMESAGE = .TRUE.
              LLMESLE2 = .TRUE.
            ENDIF
            KINSPEC  = INSERT(KINSPEC,NBITS (IZBO   ),IZBP   )
          ELSE
            KINSPEC  = INSERT(KINSPEC,IZ    ,IZBP   )
          ENDIF  

!*          7.3         HIGH RESOLUTION TOVS/RTOVS

        ELSEIF(KCDTYP.EQ.NGTHR2.OR.
     &   KCDTYP.EQ.NGTHR1    ) THEN
          IA = 0
          IB = 0
          IC = 0
          IV = 0
          IW = 0
          IX = 0
          IY = 0
          IZ = 0
          CALL TOVSHRIS(KBCDTYP,KCHAN,KINS,KDPT,KSTID,
     &     IA,IB,IC,IV,IW,IX,IY,IZ       )

!*          7.3.1       INST. TYPE


!*          7.3.1.1     CHECK IF BIT STRUCTURE DEFINED

          IBPINTP = NCMITBP(KOCMAP,KOTMAP)
          IBOINTP = NCMITOC(KOCMAP,KOTMAP)
          IF(IBPINTP.EQ.NMDI.OR.
     &     IBOINTP.EQ.NMDI    )        THEN
            WRITE(NOUT,'(''0ERROR IN SUBROUTINE OBINSSP'')')
            WRITE(NOUT,'('' FOR INS. TYPE'')')
            LLMESAGE = .TRUE.
            LLMESLE1 = .TRUE.
            GO TO 12
          ENDIF

!*          7.3.1.2     CHECK IF IT CAN BE STORED; IF IT CAN NOT
!                       SET ALL BITS TO 1

          IF(KINSTP.GT.NBITS (IBOINTP))   THEN
            IF(KINSTP.NE.NMDI)              THEN
              WRITE(NOUT,'('' WARNING IN SUBROUTINE OBINSSP'')')
              WRITE(NOUT,'('' INS. TYPE LONGER THEN NO. OF BITS'',
     &         '' RESERVED'')')
              WRITE(NOUT,'('' INS. TYPE  :'',I10)')   KINSTP
              WRITE(NOUT,'('' NO. OF BITS:'',I10)')   IBOINTP
              LLMESAGE = .TRUE.
              LLMESLE2 = .TRUE.
            ENDIF
            KINSPEC  = INSERT(KINSPEC,NBITS (IBOINTP),IBPINTP)
          ELSE
            KINSPEC  = INSERT(KINSPEC,KINSTP,IBPINTP)
          ENDIF  

!*          7.3.2       A PARAMETER


!*          7.3.2.1     CHECK IF BIT STRUCTURE DEFINED

          IABP   = NTOAABP(KOCMAP       )
          IABO   = NTOAAOC(KOCMAP       )
          IF(IABP  .EQ.NMDI.OR.
     &     IABO  .EQ.NMDI    )        THEN
            WRITE(NOUT,'(''0ERROR IN SUBROUTINE OBINSSP'')')
            WRITE(NOUT,'('' FOR A PARAM.'')')
            LLMESAGE = .TRUE.
            LLMESLE1 = .TRUE.
            GO TO 12
          ENDIF

!*          7.3.2.2     CHECK IF IT CAN BE STORED; IF IT CAN NOT
!                       SET ALL BITS TO 1

          IF(IA   .GT.NBITS (IABO  ))   THEN
            IF(IA.NE.NMDI)                THEN
              WRITE(NOUT,'('' WARNING IN SUBROUTINE OBINSSP'')')
              WRITE(NOUT,'('' A PARAM. LONGER THEN NO. OF BITS'',
     &         '' RESERVED'')')
              WRITE(NOUT,'('' A          :'',I10)')   IA
              WRITE(NOUT,'('' NO. OF BITS:'',I10)')   IABO
              LLMESAGE = .TRUE.
              LLMESLE2 = .TRUE.
            ENDIF
            KINSPEC  = INSERT(KINSPEC,NBITS (IABO   ),IABP   )
          ELSE
            KINSPEC  = INSERT(KINSPEC,IA    ,IABP   )
          ENDIF  

!*          7.3.3       B PARAMETER


!*          7.3.3.1     CHECK IF BIT STRUCTURE DEFINED

          IBBP   = NTOBBBP(KOCMAP       )
          IBBO   = NTOBBOC(KOCMAP       )
          IF(IBBP  .EQ.NMDI.OR.
     &     IBBO  .EQ.NMDI    )        THEN
            WRITE(NOUT,'(''0ERROR IN SUBROUTINE OBINSSP'')')
            WRITE(NOUT,'('' FOR B PARAM.'')')
            LLMESAGE = .TRUE.
            LLMESLE1 = .TRUE.
            GO TO 12
          ENDIF

!*          7.3.3.2     CHECK IF IT CAN BE STORED; IF IT CAN NOT
!                       SET ALL BITS TO 1

          IF(IB   .GT.NBITS (IBBO  ))   THEN
            IF(IB.NE.NMDI)                THEN
              WRITE(NOUT,'('' WARNING IN SUBROUTINE OBINSSP'')')
              WRITE(NOUT,'('' B PARAM. LONGER THEN NO. OF BITS'',
     &         '' RESERVED'')')
              WRITE(NOUT,'('' B          :'',I10)')   IB
              WRITE(NOUT,'('' NO. OF BITS:'',I10)')   IBBO
              LLMESAGE = .TRUE.
              LLMESLE2 = .TRUE.
            ENDIF
            KINSPEC  = INSERT(KINSPEC,NBITS (IBBO   ),IBBP   )
          ELSE
            KINSPEC  = INSERT(KINSPEC,IB    ,IBBP   )
          ENDIF  

!*          7.3.4       C PARAMETER


!*          7.3.4.1     CHECK IF BIT STRUCTURE DEFINED

          ICBP      = NTOCCBP(KOCMAP       )
          ICBO      = NTOCCOC(KOCMAP       )
          IF(ICBP   .EQ.NMDI.OR.
     &     ICBO   .EQ.NMDI    )        THEN
            WRITE(NOUT,'(''0ERROR IN SUBROUTINE OBINSSP'')')
            WRITE(NOUT,'('' FOR C PARAM.'')')
            LLMESAGE = .TRUE.
            LLMESLE1 = .TRUE.
            GO TO 12
          ENDIF

!*          7.3.4.2     CHECK IF IT CAN BE STORED; IF IT CAN NOT
!                       SET ALL BITS TO 1

          IF(IC    .GT.NBITS (ICBO   ))   THEN
            IF(IC.NE.NMDI)                  THEN
              WRITE(NOUT,'('' WARNING IN SUBROUTINE OBINSSP'')')
              WRITE(NOUT,'('' IC PARAM. LONGER THEN NO. OF BITS'',
     &         '' RESERVED'')')
              WRITE(NOUT,'('' IC         :'',I10)')   IC
              WRITE(NOUT,'('' NO. OF BITS:'',I10)')   ICBO
              LLMESAGE = .TRUE.
              LLMESLE2 = .TRUE.
            ENDIF
            KINSPEC  = INSERT(KINSPEC,NBITS (ICBO   ),ICBP   )
          ELSE
            KINSPEC  = INSERT(KINSPEC,IC    ,ICBP   )
          ENDIF  

!*          7.3.5       V PARAMETER


!*          7.3.5.1     CHECK IF BIT STRUCTURE DEFINED

          IVBP    = NTOVVBP(KOCMAP       )
          IVBO    = NTOVVOC(KOCMAP       )
          IF(IVBP   .EQ.NMDI.OR.
     &     IVBO   .EQ.NMDI    )        THEN
            WRITE(NOUT,'(''0ERROR IN SUBROUTINE OBINSSP'')')
            WRITE(NOUT,'('' FOR V PARAM.'')')
            LLMESAGE = .TRUE.
            LLMESLE1 = .TRUE.
            GO TO 12
          ENDIF

!*          7.3.5.2     CHECK IF IT CAN BE STORED; IF IT CAN NOT
!                       SET ALL BITS TO 1

          IF(IV    .GT.NBITS (IVBO   ))   THEN
            IF(IV.NE.NMDI)                  THEN
              WRITE(NOUT,'('' WARNING IN SUBROUTINE OBINSSP'')')
              WRITE(NOUT,'('' V PARAM. LONGER THEN NO. OF BITS'',
     &         '' RESERVED'')')
              WRITE(NOUT,'('' V          :'',I10)')   IV
              WRITE(NOUT,'('' NO. OF BITS:'',I10)')   IVBO
              LLMESAGE = .TRUE.
              LLMESLE2 = .TRUE.
            ENDIF
            KINSPEC  = INSERT(KINSPEC,NBITS (IVBO   ),IVBP   )
          ELSE
            KINSPEC  = INSERT(KINSPEC,IV    ,IVBP   )
          ENDIF  

!*          7.3.6       W PARAMETER


!*          7.3.6.1     CHECK IF BIT STRUCTURE DEFINED

          IWBP    = NTOWWBP(KOCMAP       )
          IWBO    = NTOWWOC(KOCMAP       )
          IF(IWBP   .EQ.NMDI.OR.
     &     IWBO   .EQ.NMDI    )        THEN
            WRITE(NOUT,'(''0ERROR IN SUBROUTINE OBINSSP'')')
            WRITE(NOUT,'('' FOR W PARAM.'')')
            LLMESAGE = .TRUE.
            LLMESLE1 = .TRUE.
            GO TO 12
          ENDIF

!*          7.3.6.2     CHECK IF IT CAN BE STORED; IF IT CAN NOT
!                       SET ALL BITS TO 1

          IF(IW    .GT.NBITS (IWBO   ))   THEN
            IF(IW.NE.NMDI)                  THEN
              WRITE(NOUT,'('' WARNING IN SUBROUTINE OBINSSP'')')
              WRITE(NOUT,'('' W PARAM. LONGER THEN NO. OF BITS'',
     &         '' RESERVED'')')
              WRITE(NOUT,'('' W          :'',I10)')   IW
              WRITE(NOUT,'('' NO. OF BITS:'',I10)')   IWBO
              LLMESAGE = .TRUE.
              LLMESLE2 = .TRUE.
            ENDIF
            KINSPEC  = INSERT(KINSPEC,NBITS (IWBO   ),IWBP   )
          ELSE
            KINSPEC  = INSERT(KINSPEC,IW    ,IWBP   )
          ENDIF  

!*          7.3.7       X PARAMETER


!*          7.3.7.1     CHECK IF BIT STRUCTURE DEFINED

          IXBP    = NTOXXBP(KOCMAP       )
          IXBO    = NTOXXOC(KOCMAP       )
          IF(IXBP   .EQ.NMDI.OR.
     &     IXBO   .EQ.NMDI    )        THEN
            WRITE(NOUT,'(''0ERROR IN SUBROUTINE OBINSSP'')')
            WRITE(NOUT,'('' FOR X PARAM.'')')
            LLMESAGE = .TRUE.
            LLMESLE1 = .TRUE.
            GO TO 12
          ENDIF

!*          7.3.7.2     CHECK IF IT CAN BE STORED; IF IT CAN NOT
!                       SET ALL BITS TO 1

          IF(IX    .GT.NBITS (IXBO   ))   THEN
            IF(IX.NE.NMDI)                  THEN
              WRITE(NOUT,'('' WARNING IN SUBROUTINE OBINSSP'')')
              WRITE(NOUT,'('' X PARAM. LONGER THEN NO. OF BITS'',
     &         '' RESERVED'')')
              WRITE(NOUT,'('' X          :'',I10)')   IX
              WRITE(NOUT,'('' NO. OF BITS:'',I10)')   IXBO
              LLMESAGE = .TRUE.
              LLMESLE2 = .TRUE.
            ENDIF
            KINSPEC  = INSERT(KINSPEC,NBITS (IXBO   ),IXBP   )
          ELSE
            KINSPEC  = INSERT(KINSPEC,IX    ,IXBP   )
          ENDIF  

!*          7.3.8       Y PARAMETER


!*          7.3.8.1     CHECK IF BIT STRUCTURE DEFINED

          IYBP    = NTOYYBP(KOCMAP       )
          IYBO    = NTOYYOC(KOCMAP       )
          IF(IYBP   .EQ.NMDI.OR.
     &     IYBO   .EQ.NMDI    )        THEN
            WRITE(NOUT,'(''0ERROR IN SUBROUTINE OBINSSP'')')
            WRITE(NOUT,'('' FOR Y PARAM.'')')
            LLMESAGE = .TRUE.
            LLMESLE1 = .TRUE.
            GO TO 12
          ENDIF

!*          7.3.8.2     CHECK IF IT CAN BE STORED; IF IT CAN NOT
!                       SET ALL BITS TO 1

          IF(IY    .GT.NBITS (IYBO   ))   THEN
            IF(IY.NE.NMDI)                  THEN
              WRITE(NOUT,'('' WARNING IN SUBROUTINE OBINSSP'')')
              WRITE(NOUT,'('' Y PARAM. LONGER THEN NO. OF BITS'',
     &         '' RESERVED'')')
              WRITE(NOUT,'('' Y          :'',I10)')   IY
              WRITE(NOUT,'('' NO. OF BITS:'',I10)')   IYBO
              LLMESAGE = .TRUE.
              LLMESLE2 = .TRUE.
            ENDIF
            KINSPEC  = INSERT(KINSPEC,NBITS (IYBO   ),IYBP   )
          ELSE
            KINSPEC  = INSERT(KINSPEC,IY    ,IYBP   )
          ENDIF  

!*          7.3.9       Z PARAMETER


!*          7.3.9.1     CHECK IF BIT STRUCTURE DEFINED

          IZBP    = NTOZZBP(KOCMAP       )
          IZBO    = NTOZZOC(KOCMAP       )
          IF(IZBP   .EQ.NMDI.OR.
     &     IZBO   .EQ.NMDI    )        THEN
            WRITE(NOUT,'(''0ERROR IN SUBROUTINE OBINSSP'')')
            WRITE(NOUT,'('' FOR Z PARAM.'')')
            LLMESAGE = .TRUE.
            LLMESLE1 = .TRUE.
            GO TO 12
          ENDIF

!*          7.3.9.2     CHECK IF IT CAN BE STORED; IF IT CAN NOT
!                       SET ALL BITS TO 1

          IF(IZ    .GT.NBITS (IZBO   ))   THEN
            IF(IZ.NE.NMDI)                  THEN
              WRITE(NOUT,'('' WARNING IN SUBROUTINE OBINSSP'')')
              WRITE(NOUT,'('' Z PARAM. LONGER THEN NO. OF BITS'',
     &         '' RESERVED'')')
              WRITE(NOUT,'('' Z          :'',I10)')   IZ
              WRITE(NOUT,'('' NO. OF BITS:'',I10)')   IZBO
              LLMESAGE = .TRUE.
              LLMESLE2 = .TRUE.
            ENDIF
            KINSPEC  = INSERT(KINSPEC,NBITS (IZBO   ),IZBP   )
          ELSE
            KINSPEC  = INSERT(KINSPEC,IZ    ,IZBP   )
          ENDIF  

!*          7.4         HIGH RESOLUTION ATOVS

        ELSEIF(KCDTYP.EQ.NGTHRB)     THEN
          IA = 0
          IB = 0
          IC = 0
          IV = 0
          IW = 0
          IX = 0
          IY = 0
          IZ = 0
          CALL TOVSHRIS(KBCDTYP,KCHAN,KINS,KDPT,KSTID,
     &     IA,IB,IC,IV,IW,IX,IY,IZ       )

!*          7.4.1       INST. TYPE


!*          7.4.1.1     CHECK IF BIT STRUCTURE DEFINED

          IBPINTP = NCMITBP(KOCMAP,KOTMAP)
          IBOINTP = NCMITOC(KOCMAP,KOTMAP)
          IF(IBPINTP.EQ.NMDI.OR.
     &     IBOINTP.EQ.NMDI    )        THEN
            WRITE(NOUT,'(''0ERROR IN SUBROUTINE OBINSSP'')')
            WRITE(NOUT,'('' FOR INS. TYPE'')')
            LLMESAGE = .TRUE.
            LLMESLE1 = .TRUE.
            GO TO 12
          ENDIF

!*          7.4.1.2     CHECK IF IT CAN BE STORED; IF IT CAN NOT
!                       SET ALL BITS TO 1

          IF(KINSTP.GT.NBITS (IBOINTP))   THEN
            IF(KINSTP.NE.NMDI)              THEN
              WRITE(NOUT,'('' WARNING IN SUBROUTINE OBINSSP'')')
              WRITE(NOUT,'('' INS. TYPE LONGER THEN NO. OF BITS'',
     &         '' RESERVED'')')
              WRITE(NOUT,'('' INS. TYPE  :'',I10)')   KINSTP
              WRITE(NOUT,'('' NO. OF BITS:'',I10)')   IBOINTP
              LLMESAGE = .TRUE.
              LLMESLE2 = .TRUE.
            ENDIF
            KINSPEC  = INSERT(KINSPEC,NBITS (IBOINTP),IBPINTP)
          ELSE
            KINSPEC  = INSERT(KINSPEC,KINSTP,IBPINTP)
          ENDIF  

!*          7.4.2       A PARAMETER


!*          7.4.2.1     CHECK IF BIT STRUCTURE DEFINED

          IABP   = NTOAABP(KOCMAP       )
          IABO   = NTOAAOC(KOCMAP       )
          IF(IABP  .EQ.NMDI.OR.
     &     IABO  .EQ.NMDI    )        THEN
            WRITE(NOUT,'(''0ERROR IN SUBROUTINE OBINSSP'')')
            WRITE(NOUT,'('' FOR A PARAM.'')')
            LLMESAGE = .TRUE.
            LLMESLE1 = .TRUE.
            GO TO 12
          ENDIF

!*          7.4.2.2     CHECK IF IT CAN BE STORED; IF IT CAN NOT
!                       SET ALL BITS TO 1

          IF(IA   .GT.NBITS (IABO  ))   THEN
            IF(IA.NE.NMDI)                THEN
              WRITE(NOUT,'('' WARNING IN SUBROUTINE OBINSSP'')')
              WRITE(NOUT,'('' A PARAM. LONGER THEN NO. OF BITS'',
     &         '' RESERVED'')')
              WRITE(NOUT,'('' A          :'',I10)')   IA
              WRITE(NOUT,'('' NO. OF BITS:'',I10)')   IABO
              LLMESAGE = .TRUE.
              LLMESLE2 = .TRUE.
            ENDIF
            KINSPEC  = INSERT(KINSPEC,NBITS (IABO   ),IABP   )
          ELSE
            KINSPEC  = INSERT(KINSPEC,IA    ,IABP   )
          ENDIF  

!*          7.4.3       B PARAMETER


!*          7.4.3.1     CHECK IF BIT STRUCTURE DEFINED

          IBBP   = NTOBBBP(KOCMAP       )
          IBBO   = NTOBBOC(KOCMAP       )
          IF(IBBP  .EQ.NMDI.OR.
     &     IBBO  .EQ.NMDI    )        THEN
            WRITE(NOUT,'(''0ERROR IN SUBROUTINE OBINSSP'')')
            WRITE(NOUT,'('' FOR B PARAM.'')')
            LLMESAGE = .TRUE.
            LLMESLE1 = .TRUE.
            GO TO 12
          ENDIF

!*          7.4.3.2     CHECK IF IT CAN BE STORED; IF IT CAN NOT
!                       SET ALL BITS TO 1

          IF(IB   .GT.NBITS (IBBO  ))   THEN
            IF(IB.NE.NMDI)                THEN
              WRITE(NOUT,'('' WARNING IN SUBROUTINE OBINSSP'')')
              WRITE(NOUT,'('' B PARAM. LONGER THEN NO. OF BITS'',
     &         '' RESERVED'')')
              WRITE(NOUT,'('' B          :'',I10)')   IB
              WRITE(NOUT,'('' NO. OF BITS:'',I10)')   IBBO
              LLMESAGE = .TRUE.
              LLMESLE2 = .TRUE.
            ENDIF
            KINSPEC  = INSERT(KINSPEC,NBITS (IBBO   ),IBBP   )
          ELSE
            KINSPEC  = INSERT(KINSPEC,IB    ,IBBP   )
          ENDIF  

!*          7.4.4       C PARAMETER


!*          7.4.4.1     CHECK IF BIT STRUCTURE DEFINED

          ICBP      = NTOCCBP(KOCMAP       )
          ICBO      = NTOCCOC(KOCMAP       )
          IF(ICBP   .EQ.NMDI.OR.
     &     ICBO   .EQ.NMDI    )        THEN
            WRITE(NOUT,'(''0ERROR IN SUBROUTINE OBINSSP'')')
            WRITE(NOUT,'('' FOR C PARAM.'')')
            LLMESAGE = .TRUE.
            LLMESLE1 = .TRUE.
            GO TO 12
          ENDIF

!*          7.4.4.2     CHECK IF IT CAN BE STORED; IF IT CAN NOT
!                       SET ALL BITS TO 1

          IF(IC    .GT.NBITS (ICBO   ))   THEN
            IF(IC.NE.NMDI)                  THEN
              WRITE(NOUT,'('' WARNING IN SUBROUTINE OBINSSP'')')
              WRITE(NOUT,'('' IC PARAM. LONGER THEN NO. OF BITS'',
     &         '' RESERVED'')')
              WRITE(NOUT,'('' IC         :'',I10)')   IC
              WRITE(NOUT,'('' NO. OF BITS:'',I10)')   ICBO
              LLMESAGE = .TRUE.
              LLMESLE2 = .TRUE.
            ENDIF
            KINSPEC  = INSERT(KINSPEC,NBITS (ICBO   ),ICBP   )
          ELSE
            KINSPEC  = INSERT(KINSPEC,IC    ,ICBP   )
          ENDIF  

!*          7.4.5       V PARAMETER


!*          7.4.5.1     CHECK IF BIT STRUCTURE DEFINED

          IVBP    = NTOVVBP(KOCMAP       )
          IVBO    = NTOVVOC(KOCMAP       )
          IF(IVBP   .EQ.NMDI.OR.
     &     IVBO   .EQ.NMDI    )        THEN
            WRITE(NOUT,'(''0ERROR IN SUBROUTINE OBINSSP'')')
            WRITE(NOUT,'('' FOR V PARAM.'')')
            LLMESAGE = .TRUE.
            LLMESLE1 = .TRUE.
            GO TO 12
          ENDIF

!*          7.4.5.2     CHECK IF IT CAN BE STORED; IF IT CAN NOT
!                       SET ALL BITS TO 1

          IF(IV    .GT.NBITS (IVBO   ))   THEN
            IF(IV.NE.NMDI)                  THEN
              WRITE(NOUT,'('' WARNING IN SUBROUTINE OBINSSP'')')
              WRITE(NOUT,'('' V PARAM. LONGER THEN NO. OF BITS'',
     &         '' RESERVED'')')
              WRITE(NOUT,'('' V          :'',I10)')   IV
              WRITE(NOUT,'('' NO. OF BITS:'',I10)')   IVBO
              LLMESAGE = .TRUE.
              LLMESLE2 = .TRUE.
            ENDIF
            KINSPEC  = INSERT(KINSPEC,NBITS (IVBO   ),IVBP   )
          ELSE
            KINSPEC  = INSERT(KINSPEC,IV    ,IVBP   )
          ENDIF  

!*          7.4.6       W PARAMETER


!*          7.4.6.1     CHECK IF BIT STRUCTURE DEFINED

          IWBP    = NTOWWBP(KOCMAP       )
          IWBO    = NTOWWOC(KOCMAP       )
          IF(IWBP   .EQ.NMDI.OR.
     &     IWBO   .EQ.NMDI    )        THEN
            WRITE(NOUT,'(''0ERROR IN SUBROUTINE OBINSSP'')')
            WRITE(NOUT,'('' FOR W PARAM.'')')
            LLMESAGE = .TRUE.
            LLMESLE1 = .TRUE.
            GO TO 12
          ENDIF

!*          7.4.6.2     CHECK IF IT CAN BE STORED; IF IT CAN NOT
!                       SET ALL BITS TO 1

          IF(IW    .GT.NBITS (IWBO   ))   THEN
            IF(IW.NE.NMDI)                  THEN
              WRITE(NOUT,'('' WARNING IN SUBROUTINE OBINSSP'')')
              WRITE(NOUT,'('' W PARAM. LONGER THEN NO. OF BITS'',
     &         '' RESERVED'')')
              WRITE(NOUT,'('' W          :'',I10)')   IW
              WRITE(NOUT,'('' NO. OF BITS:'',I10)')   IWBO
              LLMESAGE = .TRUE.
              LLMESLE2 = .TRUE.
            ENDIF
            KINSPEC  = INSERT(KINSPEC,NBITS (IWBO   ),IWBP   )
          ELSE
            KINSPEC  = INSERT(KINSPEC,IW    ,IWBP   )
          ENDIF  

!*          7.4.7       X PARAMETER


!*          7.4.7.1     CHECK IF BIT STRUCTURE DEFINED

          IXBP    = NTOXXBP(KOCMAP       )
          IXBO    = NTOXXOC(KOCMAP       )
          IF(IXBP   .EQ.NMDI.OR.
     &     IXBO   .EQ.NMDI    )        THEN
            WRITE(NOUT,'(''0ERROR IN SUBROUTINE OBINSSP'')')
            WRITE(NOUT,'('' FOR X PARAM.'')')
            LLMESAGE = .TRUE.
            LLMESLE1 = .TRUE.
            GO TO 12
          ENDIF

!*          7.4.7.2     CHECK IF IT CAN BE STORED; IF IT CAN NOT
!                       SET ALL BITS TO 1

          IF(IX    .GT.NBITS (IXBO   ))   THEN
            IF(IX.NE.NMDI)                  THEN
              WRITE(NOUT,'('' WARNING IN SUBROUTINE OBINSSP'')')
              WRITE(NOUT,'('' X PARAM. LONGER THEN NO. OF BITS'',
     &         '' RESERVED'')')
              WRITE(NOUT,'('' X          :'',I10)')   IX
              WRITE(NOUT,'('' NO. OF BITS:'',I10)')   IXBO
              LLMESAGE = .TRUE.
              LLMESLE2 = .TRUE.
            ENDIF
            KINSPEC  = INSERT(KINSPEC,NBITS (IXBO   ),IXBP   )
          ELSE
            KINSPEC  = INSERT(KINSPEC,IX    ,IXBP   )
          ENDIF  

!*          7.4.8       Y PARAMETER


!*          7.4.8.1     CHECK IF BIT STRUCTURE DEFINED

          IYBP    = NTOYYBP(KOCMAP       )
          IYBO    = NTOYYOC(KOCMAP       )
          IF(IYBP   .EQ.NMDI.OR.
     &     IYBO   .EQ.NMDI    )        THEN
            WRITE(NOUT,'(''0ERROR IN SUBROUTINE OBINSSP'')')
            WRITE(NOUT,'('' FOR Y PARAM.'')')
            LLMESAGE = .TRUE.
            LLMESLE1 = .TRUE.
            GO TO 12
          ENDIF

!*          7.4.8.2     CHECK IF IT CAN BE STORED; IF IT CAN NOT
!                       SET ALL BITS TO 1

          IF(IY    .GT.NBITS (IYBO   ))   THEN
            IF(IY.NE.NMDI)                  THEN
              WRITE(NOUT,'('' WARNING IN SUBROUTINE OBINSSP'')')
              WRITE(NOUT,'('' Y PARAM. LONGER THEN NO. OF BITS'',
     &         '' RESERVED'')')
              WRITE(NOUT,'('' Y          :'',I10)')   IY
              WRITE(NOUT,'('' NO. OF BITS:'',I10)')   IYBO
              LLMESAGE = .TRUE.
              LLMESLE2 = .TRUE.
            ENDIF
            KINSPEC  = INSERT(KINSPEC,NBITS (IYBO   ),IYBP   )
          ELSE
            KINSPEC  = INSERT(KINSPEC,IY    ,IYBP   )
          ENDIF  

!*          7.4.9       Z PARAMETER


!*          7.4.9.1     CHECK IF BIT STRUCTURE DEFINED

          IZBP    = NTOZZBP(KOCMAP       )
          IZBO    = NTOZZOC(KOCMAP       )
          IF(IZBP   .EQ.NMDI.OR.
     &     IZBO   .EQ.NMDI    )        THEN
            WRITE(NOUT,'(''0ERROR IN SUBROUTINE OBINSSP'')')
            WRITE(NOUT,'('' FOR Z PARAM.'')')
            LLMESAGE = .TRUE.
            LLMESLE1 = .TRUE.
            GO TO 12
          ENDIF

!*          7.4.9.2     CHECK IF IT CAN BE STORED; IF IT CAN NOT
!                       SET ALL BITS TO 1

          IF(IZ    .GT.NBITS (IZBO   ))   THEN
            IF(IZ.NE.NMDI)                  THEN
              WRITE(NOUT,'('' WARNING IN SUBROUTINE OBINSSP'')')
              WRITE(NOUT,'('' Z PARAM. LONGER THEN NO. OF BITS'',
     &         '' RESERVED'')')
              WRITE(NOUT,'('' Z          :'',I10)')   IZ
              WRITE(NOUT,'('' NO. OF BITS:'',I10)')   IZBO
              LLMESAGE = .TRUE.
              LLMESLE2 = .TRUE.
            ENDIF
            KINSPEC  = INSERT(KINSPEC,NBITS (IZBO   ),IZBP   )
          ELSE
            KINSPEC  = INSERT(KINSPEC,IZ    ,IZBP   )
          ENDIF  

!*          7.5         SSMI/TRMM

        ELSEIF(KCDTYP.EQ.NSSMI )     THEN
          KINSPEC = NMDI   

!*          7.6         NOT EXPECTED CODE TYPE

        ELSE
          WRITE(NOUT,'(''0ERROR IN SUBROUTINE OBINSSP'')')
          WRITE(NOUT,'('' NOT EXPECTED SATEM CODE TYPE'')')
          WRITE(NOUT,'('' CODE TYPE:'',I10)') KCDTYP
          CALL ENDRUN
        ENDIF
!*
!-----------------------------------------------------------------------

!        8.             PAOB INSTRUMENT SPECIFICATIONS
!                       ------------------------------

      ELSEIF(KOBTYP.EQ.NPAOB )     THEN

!*          8.1         INST. TYPE


!*          8.1.1       CHECK IF BIT STRUCTURE DEFINED

        IBPINTP = NCMITBP(KOCMAP,KOTMAP)
        IBOINTP = NCMITOC(KOCMAP,KOTMAP)
        IF(IBPINTP.EQ.NMDI.OR.
     &   IBOINTP.EQ.NMDI    )        THEN
          WRITE(NOUT,'(''0ERROR IN SUBROUTINE OBINSSP'')')
          WRITE(NOUT,'('' FOR INS. TYPE'')')
          LLMESAGE = .TRUE.
          LLMESLE1 = .TRUE.
          GO TO 12
        ENDIF

!*          8.1.2       CHECK IF IT CAN BE STORED; IF IT CAN NOT
!                       SET ALL BITS TO 1

        IF(KINSTP.GT.NBITS (IBOINTP))   THEN
          IF(KINSTP.NE.NMDI)              THEN
            WRITE(NOUT,'('' WARNING IN SUBROUTINE OBINSSP'')')
            WRITE(NOUT,'('' INS. TYPE LONGER THEN NO. OF BITS'',
     &       '' RESERVED'')')
            WRITE(NOUT,'('' INS. TYPE  :'',I10)')   KINSTP
            WRITE(NOUT,'('' NO. OF BITS:'',I10)')   IBOINTP
            LLMESAGE = .TRUE.
            LLMESLE2 = .TRUE.
          ENDIF
          KINSPEC  = INSERT(KINSPEC,NBITS (IBOINTP),IBPINTP)
        ELSE
          KINSPEC  = INSERT(KINSPEC,KINSTP,IBPINTP)
        ENDIF  
!*
!-----------------------------------------------------------------------

!        9.             SCAT. INSTRUMENT SPECIFICATIONS
!                       -------------------------------

      ELSEIF(KOBTYP.EQ.NSCATT)     THEN

!*          9.1         INST. TYPE


!*          9.1.1       CHECK IF BIT STRUCTURE DEFINED

        IBPINTP = NCMITBP(KOCMAP,KOTMAP)
        IBOINTP = NCMITOC(KOCMAP,KOTMAP)
        IF(IBPINTP.EQ.NMDI.OR.
     &   IBOINTP.EQ.NMDI    )        THEN
          WRITE(NOUT,'(''0ERROR IN SUBROUTINE OBINSSP'')')
          WRITE(NOUT,'('' FOR INS. TYPE'')')
          LLMESAGE = .TRUE.
          LLMESLE1 = .TRUE.
          GO TO 12
        ENDIF

!*          9.1.2       CHECK IF IT CAN BE STORED; IF IT CAN NOT
!                       SET ALL BITS TO 1

        IF(KINSTP.GT.NBITS (IBOINTP))   THEN
          IF(KINSTP.NE.NMDI)              THEN
            WRITE(NOUT,'('' WARNING IN SUBROUTINE OBINSSP'')')
            WRITE(NOUT,'('' INS. TYPE LONGER THEN NO. OF BITS'',
     &       '' RESERVED'')')
            WRITE(NOUT,'('' INS. TYPE  :'',I10)')   KINSTP
            WRITE(NOUT,'('' NO. OF BITS:'',I10)')   IBOINTP
            LLMESAGE = .TRUE.
            LLMESLE2 = .TRUE.
          ENDIF
          KINSPEC  = INSERT(KINSPEC,NBITS (IBOINTP),IBPINTP)
        ELSE
          KINSPEC  = INSERT(KINSPEC,KINSTP,IBPINTP)
        ENDIF  
!*
!-----------------------------------------------------------------------

!        10.            RAW RADIANCES INSTRUMENT SPECIFICATIONS
!                       ---------------------------------------

      ELSEIF(KOBTYP.EQ.NRARAD)     THEN
!*
!-----------------------------------------------------------------------

!        11.            UNKNOWN OBS. TYPE
!                       -----------------

      ELSE
        WRITE(NOUT,'(''0ERROR IN SUBROUTINE OBINSSP'')')
        WRITE(NOUT,'('' OBS. TYPE NOT KNOWN:'',I10)') KOBTYP
        CALL ENDRUN
      ENDIF
!*
!-----------------------------------------------------------------------

!        12.            MESSAGES
!                       --------

 12   CONTINUE
      IF(LLMESAGE)          THEN
        IF(LLMESLE1)          THEN
          WRITE(NOUT,'('' BIT STRUCTURE NOT DEFINED'')')
          WRITE(NOUT,'('' OBS. TYPE:'',I10)') KOBTYP
          WRITE(NOUT,'('' CODE TYPE:'',I10)') KCDTYP
          CALL ENDRUN
        ENDIF
        IF(LLMESLE2)          THEN
          WRITE(NOUT,'('' ALL BITS SET 1'')')
          WRITE(NOUT,'('' OBS. TYPE  :'',I10)')   KOBTYP
          WRITE(NOUT,'('' CODE TYPE  :'',I10)')   KCDTYP
          WRITE(NOUT,'('' LATITUDE   :'',F10.2)') PLAT
          WRITE(NOUT,'('' LONGITUDE  :'',F10.2)') PLON
        ENDIF
      ENDIF
!*
!-----------------------------------------------------------------------

!        13.            RETURN
!                       ------

      RETURN
      END SUBROUTINE OBINSSP
