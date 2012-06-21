      SUBROUTINE UPDTIDE


      USE YOMDIM   , ONLY : NXMAX
      USE YOMCST   , ONLY : RDAY
      USE YOMLUN   , ONLY : NULOUT   ,NTIDE
      USE YOMNMIA  , ONLY : NTIDLEN  ,NVMODT   ,NTIDL    ,NXTIDE
      USE YOMNMIB  , ONLY : TIDE
      USE YOMRIP   , ONLY : NINDAT   ,NSSSSS
      USE YOMCT0   , ONLY : LARPEGEF

#ifdef DOC

!**** *UPDTIDE* - ROUTINE TO WRITE THE TOTAL TENDENCIES ON UNIT "NTIDE".

!     PURPOSE.   TO WRITE ON UNIT "NTIDE" THE TOTAL TENDENCIES (adiabatic
!     --------   + the filtered physical parts) AT THE PRESENT RUN OF THE
!                MODEL, AFTER THAT THE UNIT "NTIDE" HAVE BEEN UPDATED IN
!                SUTIDE. THEN, THE UNIT "NTIDE" IS CLOSED.

!**   INTERFACE.
!     ----------
!        *CALL* *UPDTIDE

!        EXPLICIT ARGUMENTS :  NONE.
!        --------------------

!        IMPLICIT ARGUMENTS :
!        --------------------
!                INPUT  :  NTIDE   (YOMLUN) : THE UNIT OF TOTAL TEND. FILE
!                INPUT  :  NTIDLEN (YOMNMI) : THE LENGTH OF AVAILABLE
!                          ADJACENT DATA, INCLUDING THE ONE WHICH IS WRITTEN
!                          IN THE PRESENT RUN (in MOPRJ and in this subroutine).
!                INPUT  :  TIDE    (YOMNMI) : THE TOTAL TEND. ARRAY
!                OUTPUT :  NTIDE   (YOMLUN) : THE UPDATED TOTAL TEND. FILE

!     METHOD.    THE UNIT "NTIDE" HAS BEEN UPDATED IN SUTIDE. ONLY THE
!     --------   MORE RECENT DATA HAVE BEEN RETAINED. A MAXIMUM NUMBER OF
!                "NTIDMAX" DAYS WITH 4 DATA PER DAY (every 6 hours) IS ALLOWED.

!                THE HISTORY FILE "NTIDE" IS UPDATED IN THIS ROUTINE : THE
!                ARTICLE AT THE DATE OF THE RUN IS WRITTEN ON THE "LFI" FILE
!                "NTIDE". THIS ARTICLE HAVE BEEN COMPUTED IN MOPRJ IN THE
!                THE ARRAY "TIDE" IN THE COMDECK "YOMNMI".

!     EXTERNALS.  NONE.
!     ----------

!     REFERENCE.  NONE.
!     ----------

!     AUTHOR.
!     -------
!        Pascal MARQUET  *METEO FRANCE*

!     MODIFICATIONS.
!     --------------
!        ORIGINAL     : 91-10-15
!        C. TEMPERTON : 93-11-01 : Option to use non-Arpege tidal file
!     ------------------------------------------------------------------
#endif
      IMPLICIT LOGICAL(L)

! ----------------------------------------------------------------------

      CHARACTER*16 CLNTIDE*8 , CLNAME
      CHARACTER CLBL0*4, CLDAT*12
      INTEGER IBLO1(18),IDDR(30),IGRIB(5000)

! ----------------------------------------------------------------------

! The time functions package is used
! (YOMCST is therefore used, for RDAY ... ):
#include "fcttim.h"

! ----------------------------------------------------------------------

!        1.  STATUS OF THE TIDAL FILE :
!            ---------------------------


      WRITE(UNIT=NULOUT,
     & FMT='(/,'' **************************************************'',
     &       ''** UPDTIDE : **************************************'')')

      IF (LARPEGEF) THEN

!       Does the file of name 'CLNTIDE' exist ?
!       Is the file of name 'CLNTIDE' opened ?
        CLNTIDE = 'NTIDE'
        INQUIRE(FILE=CLNTIDE, IOSTAT=IOS, EXIST=LLEXIST, OPENED=LLOPNED)

        IF( IOS.EQ.0 ) THEN
          INUMER  =  NTIDE
          LLERROR = .TRUE.
          IMAIL   = 1
          IF(LLEXIST) THEN
!           Yes, the file 'CLNTIDE' exist.
            IF(LLOPNED) THEN
!             Yes, the file 'CLNTIDE' is already opened.
!             The error detected are declared as fatal :
              WRITE(UNIT=NULOUT,
     &        FMT='('' THE FILE OF NAME '',A8,'' EXISTS AND IS'',
     &        '' ALREADY OPENED.'')') CLNTIDE
              CALL LFIERF(IREP,INUMER,LLERROR)
              WRITE(UNIT=NULOUT,
     &        FMT='('' THE ERRORS THAT COULD OCCUR ARE NOW '',
     &        '' CONSIDERED AS FATAL'')')
            ELSE
!             No, the file 'CLNTIDE' is not opened.
              WRITE(UNIT=NULOUT,
     &        FMT='('' THE FILE OF NAME '',A8,'' EXISTS BUT IS'',
     &        '' NOT OPENED.'')') CLNTIDE
              CALL ABOR1('ERROR IN THE STATUS OF NTIDE (IN UPDTIDE)')
            ENDIF
          ELSE
!           No, the file 'CLNTIDE' does not exist.
            WRITE(UNIT=NULOUT,
     &      FMT='('' THE FILE OF NAME '',A8,'' DOES NOT EXIST.'')')
     &      CLNTIDE
            CALL ABOR1('ERROR IN THE STATUS OF NTIDE (IN UPDTIDE)')
          ENDIF
        ELSE
          WRITE(UNIT=NULOUT,
     &    FMT='(''ERROR IN INQUIRING NTIDE FILE (IN UPDTIDE) :'',
     &    '' NAME='',A8,''  IOSTAT='',I6 )') CLNTIDE,IOS
          CALL ABOR1('ERROR IN INQUIRING NTIDE FILE (IN UPDTIDE)')
        ENDIF

! ----------------------------------------------------------------------

!        2.  THE ARTICLE OF THE PRESENT RUN
!            IS WRITTEN ON THE FILE "NTIDE".
!            -------------------------------



!        2.1 COMPUTE THE DATE OF THE ARTICLE :

!          The date information of the model is in YOMRIP :
!          NINDAT : run initial date, in the form YYYYMMDD.   (SURIP, NAMRIP)
!          NSSSSS : initial time in seconds.                  (SURIP, NAMRIP)
!          RTIMST : absolute time of the model at start, in second.   (SUCST)

!          !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
!          ! ! Be careful, the date of the fields as read in SUSPEC can be   ! !
!          ! ! different from the date of the model. See the message written ! !
!          ! ! in SUSPEC : "DATE INCOHERENCE BETWEEN FILE AND MODEL" ...     ! !
!          ! ! The date of the model as declared in NAMRIP is the truth...   ! !
!          !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!

!         In order to write the article as an element of the assimilation
!       cycles, it is checked that the present date of the model is a multiple o
!       6 hours. If it is not, the treatment of the tide with the ECMWF
!       method cannot be realized.
!         The hour must be an element of the set (00, 06, 12, 18). The value
!       "24 h"  must be avoided. Nevertheless an absolute date is used and no
!       problem should arise with such a definition of the hour...
!       ZTIME(J,24h) = ZTIME(J+1,00h)

!       A difference of  10mn = 600s  is allowed for the date on both side of
!       a round hour. In such case, this round hour will be test (modulo 6h).
        IS1 = NSSSSS - 600
        IS2 = NSSSSS + 600
        IH1 = NCTH(IS1)
        IH2 = NCTH(IS2)
        IF( IH2 .NE. (IH1+1) ) THEN
          IF( (IH2.NE.0) .AND. (IH1.NE.0) ) THEN
            WRITE(UNIT=NULOUT,
     &      FMT='(''THE DATE OF THE MODEL MUST BE A ROUND HOUR '',
     &      ''(IN UPDTIDE).'',/,
     &      ''   IS1='',I6,''  IS2='',I6,''   IH1='',I6,''  IH2='',I6)')
     &      IS1,IS2,IH1,IH2
            CALL ABOR1(' ERROR IN THE HOUR OF THE MODEL (IN UPDTIDE) ')
            ICHOUR=0
          ELSE
!           For NSSSSS=0, IH1=IH2=0 : it is a round hour ...
!           compute the round hour :
            ICHOUR = IH2
          ENDIF
        ELSE
!         compute the round hour :
          ICHOUR = IH2
        ENDIF

        IF( MOD(ICHOUR,6) .NE. 0 ) THEN
          WRITE(UNIT=NULOUT,
     &    FMT='(''THE DATE OF THE MODEL MUST BE A MULTIPLE OF 6 '',
     &    ''(IN UPDTIDE).'',/,'' DATE='',I9,'' HOUR='',I6)')
     &    NINDAT,ICHOUR
          CALL ABOR1(' ERROR IN THE HOUR OF THE MODEL (IN UPDTIDE) ')
          IYEAR  = 0
          IMONTH = 0
          IDAY   = 0
          ZTIME  = 0.
        ELSE
          IYEAR  = NCCAA( NINDAT )
          IMONTH = NMM  ( NINDAT )
          IDAY   = NDD  ( NINDAT )

!         compute the absolute date of the model in second :
          ZTIME  = RTIME( IYEAR , IMONTH , IDAY , ICHOUR*3600 )

          WRITE(UNIT=NULOUT,
     &    FMT='('' DATE='',I9,'' HOUR='',I6,'' ABSOLUTE DATE='',F15.2)')
     &    NINDAT,ICHOUR,ZTIME
        ENDIF

!        2.2 THE NAME OF THE ARTICLE IS COMPUTED.

!       Encoding of the "date" information and compute
!       the name of the article (the string CLNAME).
!       The string variable is encoded into the form :
!             CLNAME = 'YYYYMMDDHHLLVNNN'
!       where :
!        YYYY : the year.
!        MM   : the month.
!        DD   : the day.
!        HH   : the hour (the round values 00, 06, 12 or 18).
!        LL   : the value of NTIDL  (YOMNMI).
!        V    : the value of NVMODT (YOMNMI).
!        NNN  : the value of NXMAX  (YOMDIM).

        WRITE (CLNAME,'(I4,3I2,I2,I1,I3)')
     &  IYEAR , IMONTH , IDAY , ICHOUR , NTIDL , NVMODT , NXMAX


!        2.3 THE ARTICLE IS WRITTEN ON THE UNIT "INUMER=NTIDE" :
!            (the name is CLNAME, the data are in the array TIDE(1,1,NTIDLEN) of
!             length ILEN, see YOMNMI)

!       Set the length of the article
!       (see TIDE in YOMNMI, set up in MOPRJ) :
        ILEN = NVMODT*NXTIDE

        CALL LFIECR(IREP,INUMER,CLNAME,TIDE(1,1,NTIDLEN),ILEN)

        WRITE(UNIT=NULOUT,
     &  FMT='(''  +++ THE ARTICLE OF NAME '',A16,
     &  '' IS WRITTEN IN THE FILE '',A8)') CLNAME, CLNTIDE
        WRITE(UNIT=NULOUT,
     &  FMT='(''  +++ YEAR ='',I5, ''  MONTH ='',I3,
     &  ''  DAY ='' ,I3,''  HOUR ='' ,I3,''  ZTIME ='' ,F15.2,
     &  ''  NXMAX ='',I4,''  NVMODT ='',I2,''  NTIDL ='',I3)')
     &  IYEAR,IMONTH,IDAY,ICHOUR,ZTIME,NXMAX,NVMODT,NTIDL


! ----------------------------------------------------------------------

!        3.  THE UNIT "NTIDE" CAN BE CLOSED.
!            -------------------------------


        CALL LFIFER(IREP,INUMER,'KEEP')

        WRITE(UNIT=NULOUT,
     &  FMT='('' *******************************************'',/,
     &  ''  THE LFI TIDAL FILE '',A8,'' IS NOW CLOSED '')') CLNTIDE
        WRITE(UNIT=NULOUT,
     &  FMT='('' *******************************************'')')

        WRITE(UNIT=NULOUT,
     &  FMT='('' **************************************************'',
     &  ''** UPDTIDE ****************************************'',/)')

! ----------------------------------------------------------------------

      ELSE

! ----------------------------------------------------------------------


!*        7. WRITE TIDAL FILE IN "INTERNAL" FORMAT
!            -------------------------------------


!*** Disabled - only in pseudo-grib format now

      ENDIF

! ----------------------------------------------------------------------

      RETURN
      END SUBROUTINE UPDTIDE
