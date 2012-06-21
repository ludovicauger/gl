      SUBROUTINE SUTIDE


      USE YOMMSC   , ONLY : NINTLEN  ,NREALEN
      USE YOMDIM   , ONLY : NXMAX
      USE YOMCST   , ONLY : RDAY     ,R
      USE YOMLUN   , ONLY : NULOUT   ,NTIDE    ,NULERR
      USE YOMNMIA  , ONLY : CNMTIDE  ,NVMOD    ,NTIDLEN  ,NVMODT   ,
     &            NTIDL    ,NTIDMAX  ,NXTIDE
      USE YOMNMIB  , ONLY : TIDE
      USE YOMRIP   , ONLY : NINDAT   ,NSSSSS
      USE YOMCT0   , ONLY : NPROC    ,NPROCB   ,LARPEGEF ,LMESSP
      USE YOMMP    , ONLY : MYSETA   ,NPROCM   ,NVMODIST

#ifdef DOC

!**** *SUTIDE* - ROUTINE TO READ THE TOTAL TENDENCIES ON UNIT "NTIDE".

!     PURPOSE.   TO READ ON UNIT "NTIDE" THE TOTAL TENDENCIES (adiabatic
!     --------   + the filtered physical parts).

!**   INTERFACE.
!     ----------
!        *CALL* *SUTIDE

!        EXPLICIT ARGUMENTS :  NONE.
!        --------------------

!        IMPLICIT ARGUMENTS :
!        --------------------
!                INPUT  :  NTIDE   (YOMLUN) : THE UNIT OF TOTAL TEND. FILE
!                OUTPUT :  NTIDE   (YOMLUN) : THE UPDATED TOTAL TEND. FILE
!                OUTPUT :  TIDE    (YOMNMI) : THE ARRAY OF AVAILABLE TOTAL TEND.
!                OUTPUT :  NTIDLEN (YOMNMI) : THE LENGTH OF AVAILABLE
!                          ADJACENT DATA, INCLUDING THE ONE WHICH WILL BE
!                          WRITTEN IN THE PRESENT RUN (in MOPRJ and in UPDTIDE,
!                          see later).

!     METHOD.    TO READ ON UNIT "NTIDE" THE TOTAL TENDENCIES (adiabatic
!     --------   plus the filtered physical parts). ONLY THE MORE RECENT
!                DATA ARE RETAINED. THEY ARE PUT IN THE ARRAY "TIDE"  OF
!                THE COMDECK "YOMNMI". A MAXIMUM NUMBER OF "NTIDMAX" DAYS
!                WITH 4 DATA PER DAY (every 6 hours) IS ALLOWED.
!                THE HISTORY FILE "NTIDE" IS UPDATED IN THIS ROUTINE
!                (that is : to suppress the out of range data).

!     EXTERNALS.  XUTRII - sorting routine
!     ----------

!     REFERENCE.  NONE.
!     ----------

!     AUTHOR.
!     -------
!        Pascal MARQUET  *METEO FRANCE*

!     MODIFICATIONS.
!     --------------
!        ORIGINAL     : 91-10-15
!        D.Giard      : 91-12-11  correction of NTIDLEN (ILAST-IBEGIN+2)
!                                 suppression of ILENGH (useless)
!        D.Giard      : 92-03-11  correction of ZTIMIN ; changes in the
!                                 conditions of validity of an article
!        D.Giard      : 93-03-16  retention range is now 4 cycles larger ;
!                                 the most recent articles (-6h,-12h,-18h),
!                                 if they are missing, may be replaced by
!                                 the corresponding cycles at J-1.
!        C. Temperton : 93-11-01  option to use non-Arpege tidal file
!     ------------------------------------------------------------------
#endif
      IMPLICIT LOGICAL(L)

! ----------------------------------------------------------------------

      INTEGER INDEX(4*NTIDMAX), INDICE(3)
      REAL ZABST(4*NTIDMAX), ZTIMER(3,0:1)
      REAL ZTIDE( NVMODT , NXTIDE , 4*NTIDMAX )
      REAL ZBIDON( NVMODT , NXTIDE )
      LOGICAL LLPRES(3,0:1)
      CHARACTER*16 CLNAME, CLNTIDE*8 , CLWARN*39
      CHARACTER CLBL0*8,CLHEAD*4
      INTEGER IBLO1(18),IIDAT(30),IGRIB(5000)

! ----------------------------------------------------------------------

! The time functions package is used
! (YOMCST is therefore used, for RDAY ... ):
#include "fcttim.h"

! ----------------------------------------------------------------------

!        1.  OPENING OF THE TIDAL FILE :
!            ---------------------------


      WRITE(UNIT=NULOUT,
     & FMT='(/,'' **************************************************'',
     &       ''** SUTIDE : ***************************************'')')

      IF (LARPEGEF) THEN

!       Does the file of name 'CLNTIDE' exist ?
!       Is the file of name 'CLNTIDE' opened ?
        CLNTIDE = 'NTIDE'
        INQUIRE(FILE=CLNTIDE, IOSTAT=IOS, EXIST=LLEXIST, OPENED=LLOPNED)

        IF( IOS.EQ.0 ) THEN
          INUMER  =  NTIDE
          LLNAMF  = .TRUE.
          LLERROR = .TRUE.
          LLSTAT  = .TRUE.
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
     &        FMT='('' THE ERRORS THAT COULD OCCUR ARE NOW'',
     &        '' CONSIDERED AS FATAL'')')
            ELSE
!             No, the file 'CLNTIDE' is not opened.
              WRITE(UNIT=NULOUT,
     &        FMT='('' THE FILE OF NAME '',A8,'' EXISTS BUT IS'',
     &        '' NOT OPENED.'')') CLNTIDE
              IARTT = 4*(NTIDMAX+1)
              CALL LFIOUV(IREP,INUMER,LLNAMF,CLNTIDE,'OLD',
     &        LLERROR,LLSTAT,IMAIL,IARTT,IARTD)
              WRITE(UNIT=NULOUT,
     &        FMT='('' THE FILE OF NAME '',A8,'' IS NOW OPENED,'',
     &        '' WITH A PRIORI'',I6,'' ARTICLES.'')') CLNTIDE,IARTD
            ENDIF
          ELSE
!           No, the file 'CLNTIDE' does not exist.
            WRITE(UNIT=NULOUT,
     &      FMT='('' THE FILE OF NAME '',A8,'' DOES NOT EXIST.'')')
     &      CLNTIDE
            IARTT = 4*(NTIDMAX+1)
            CALL LFIOUV(IREP,INUMER,LLNAMF,CLNTIDE,'NEW',
     &      LLERROR,LLSTAT,IMAIL,IARTT,IARTD)
            WRITE(UNIT=NULOUT,
     &      FMT='('' THE FILE OF NAME '',A8,
     &      '' IS NOW CREATED AND OPENED.'')') CLNTIDE
          ENDIF
        ELSE
          WRITE(UNIT=NULOUT,
     &    FMT='(''ERROR IN INQUIRING NTIDE FILE (IN SUTIDE) :'',
     &    '' NAME='',A8,''  IOSTAT='',I6 )') CLNTIDE,IOS
          CALL ABOR1('ERROR IN INQUIRING NTIDE FILE (IN SUTIDE)')
        ENDIF

! ----------------------------------------------------------------------

!        2.  SCANNING OF THE TIDAL FILE TO RETAIN THE CORRECT ARTICLES.
!            CHECKING (AND EV. REPLACING) THE MOST RECENT ARTICLES.
!            ----------------------------------------------------------



!        2.1 CONTROL OF THE DATE OF THE MODEL:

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

!         In order to compare the articles as elements of the assimilation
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
     &      ''(IN SUTIDE).'',/,'' DATE='',I9,'' SECOND='',I6,/,
     &      ''   IS1='',I6,''  IS2='',I6,''   IH1='',I6,''  IH2='',I6)')
     &      NINDAT,NSSSSS,IS1,IS2,IH1,IH2
            ICHOUR = 0
            CALL ABOR1(' ERROR IN THE HOUR OF THE MODEL (IN SUTIDE) ')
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
     &    ''(IN SUTIDE).'',/,'' DATE='',I9,'' HOUR='',I6)')
     &    NINDAT,ICHOUR
          ZTIMAX=0.
          CALL ABOR1(' ERROR IN THE HOUR OF THE MODEL (IN SUTIDE) ')
        ELSE
          IIYEA = NCCAA( NINDAT )
          IIMON = NMM  ( NINDAT )
          IIDAY = NDD  ( NINDAT )
!         compute the absolute date of the model in second :
          ZTIMAX = RTIME( IIYEA , IIMON , IIDAY , ICHOUR*3600 )
        ENDIF


!        2.2 VARIOUS SET UP BEFORE THE "LOOP WITH GOTO" (scanning of the file)

!       Compute the absolute date of the oldest article to be treated
!       (according to YOMNMI, the maximum length of the TIDE array is
!       equal to  "4*NTIDMAX" cycles every 6h, for NTIDMAX days) :
        ZTIMIN = ZTIMAX - REAL( 4*NTIDMAX-1 )*3600.*6.
        WRITE(UNIT=NULOUT,
     &  FMT='(''   AN ARTICLE WILL BE RETAIN TO BE PUT IN THE ARRAY'',
     &  '' TIDE ONLY IF'',/,''   THE ABSOLUTE DATE IS LOCATED'',
     &  '' BETWEEN THE FOLLOWING MAX AND MIN VALUES :'',/,
     &  ''    MINIMUM DATE ='',F15.2,''   MAXIMUM DATE ='',F15.2)')
     &  ZTIMIN,ZTIMAX

!       Compute the absolute date of the oldest article to be kept in
!       file NTIDE (a margin of 4 more cycles -one day- is allowed) :
        ZTIMEX = ZTIMIN - 3600.*24.
        WRITE(UNIT=NULOUT,
     &  FMT='(''   AN ARTICLE WILL BE RETAINED IN THE FILE NTIDE'',
     &  '' ONLY IF'',/,''   THE ABSOLUTE DATE IS LOCATED'',
     &  '' BETWEEN THE FOLLOWING MAX AND MIN VALUES :'',/,
     &  ''    MINIMUM DATE ='',F15.2,''   MAXIMUM DATE ='',F15.2)')
     &  ZTIMEX,ZTIMAX

!       Compute the absolute date of the articles the presence of which
!       is to be tested :
        DO JD=0,1
          DO JR=1,3
            ZTIMER(JR,JD)= ZTIMAX - REAL(JR)*3600.*6. - REAL(JD)*
     &       3600.*24.
            LLPRES(JR,JD)= .FALSE.
          ENDDO
        ENDDO
        DO JR=1,3
          INDICE(JR)= 0
        ENDDO

!       Set to zero the number of cancelled articles :
        ICANCL = 0
!       Set to zero the number of articles present in the file and available
!       for the NNMI of the present RUN :
        ITIDLEN = 0
!       Set to zero the number of articles neither cancelled nor used :
        IKEPT = 0

!       Set the expected length of each articles :
        IEXLEN = NVMODT*NXTIDE

!       The pointer of the LFI file (INUMER=NTIDE) is set to its initial value :
        CALL LFIPOS(IREP,INUMER)


!        2.3 THE "LOOP WITH GOTO" (scanning of the file)

!     Here is the adress to come back until the file is scanned :
 9999   CONTINUE

!          This CALL give the name,  length and position of the  next  article :
!                           (CLNAME) (ILENG)    (IPOSIT)        (LLFRWD)
        LLFRWD = .TRUE.
        CALL LFICAS(IREP,INUMER,CLNAME,ILENG,IPOSIT,LLFRWD)

!          Test if the file is totally scanned :
        IF( (ILENG.EQ.0) .AND. (CLNAME.EQ.' ') ) GOTO 8888

!          Decoding of the "date" information of the name of the article CLNAME
!          The string variable is supposed to be of the form :
!               CLNAME = 'YYYYMMDDHHLLVNNN'
!          where :
!          YYYY: the year.
!          MM  : the month.
!          DD  : the day.
!          HH  : the hour (the round values 00, 06, 12 or 18).
!          LL  : the value of NTIDL  (YOMNMI) when the article have been written
!          V   : the value of NVMODT (YOMNMI) when the article have been written
!          NNN : the value of NXMAX  (YOMDIM) when the article have been written

        READ (CLNAME,'(I4,3I2,I2,I1,I3)')
     &   IYEAR , IMONTH , IDAY , IHOUR , ITIDL , IVMODT , IXMAX

!          The absolute date of the article is :
        ZTIME = RTIME( IYEAR , IMONTH , IDAY , IHOUR*3600 )
!          CLNAME have been read in the CALL LFICAS (see above)
!          ILENG  have been read in the CALL LFICAS (see above)

!          If the "date" CLNAME is out of range or truncations are wrong,
!          the article is cancelled out :
        IF ((ZTIME.GE.ZTIMAX) .OR.  (ZTIME.LT.ZTIMEX) .OR.
     &   (IXMAX.NE.NXMAX)  .OR. (IVMODT.NE.NVMODT) .OR.
     &   (ITIDL.LT.NTIDL)  .OR. (ILENG.NE.IEXLEN)       ) THEN

          CALL LFISUP(IREP,INUMER,CLNAME,ILENG)
          ICANCL = ICANCL + 1

          WRITE(UNIT=NULOUT,
     &     FMT='(''  --- THE ARTICLE OF NAME '',A16,
     &     '' IS CANCELED OUT IN THE FILE '',A8)') CLNAME,CLNTIDE
          WRITE(UNIT=NULOUT,
     &     FMT='(''  --- YEAR ='',I5, ''  MONTH ='',I3,
     &     ''  DAY ='' ,I3,''  HOUR ='' ,I3,''  ZTIME ='' ,F15.2,
     &     ''  NXMAX ='',I4,''  NVMODT ='',I2,''  NTIDL ='',I3)')
     &     IYEAR,IMONTH,IDAY,IHOUR,ZTIME,IXMAX,IVMODT,ITIDL

!          If the "date" CLNAME is too (but not too) old, the article is
!          neither cancelled nor read :
        ELSEIF (ZTIME.LT.ZTIMIN) THEN

          IKEPT = IKEPT + 1
          CALL LFILEC(IREP,INUMER,CLNAME,ZBIDON,ILENG)

          WRITE(UNIT=NULOUT,
     &     FMT='(''  &&& THE ARTICLE OF NAME '',A16,
     &     '' IS LEFT UNUSED IN THE FILE '',A8)') CLNAME,CLNTIDE
          WRITE(UNIT=NULOUT,
     &     FMT='(''  &&& YEAR ='',I5, ''  MONTH ='',I3,
     &     ''  DAY ='' ,I3,''  HOUR ='' ,I3,''  ZTIME ='' ,F15.2,
     &     ''  NXMAX ='',I4,''  NVMODT ='',I2,''  NTIDL ='',I3)')
     &     IYEAR,IMONTH,IDAY,IHOUR,ZTIME,IXMAX,IVMODT,ITIDL

!         If the "date" CLNAME is acceptable, the article is read and
!         the absolute time information is save in the array ZABST :
        ELSE

          ITIDLEN = ITIDLEN + 1
          ZABST(ITIDLEN) = ZTIME
          CALL LFILEC(IREP,INUMER,CLNAME,ZTIDE(1,1,ITIDLEN),ILENG)

          WRITE(UNIT=NULOUT,
     &     FMT='(''  +++ THE ARTICLE OF NAME '',A16,
     &     '' IS READ IN THE FILE '',A8)') CLNAME, CLNTIDE
          WRITE(UNIT=NULOUT,
     &     FMT='(''  +++ YEAR ='',I5, ''  MONTH ='',I3,
     &     ''  DAY ='' ,I3,''  HOUR ='' ,I3,''  ZTIME ='' ,F15.2,
     &     ''  NXMAX ='',I4,''  NVMODT ='',I2,''  NTIDL ='',I3)')
     &     IYEAR,IMONTH,IDAY,IHOUR,ZTIME,IXMAX,IVMODT,ITIDL

!           Check the presence of some recent articles :
          DO JD=0,1
            DO JR=1,3
              IF (ZTIME.EQ.ZTIMER(JR,JD)) THEN
                LLPRES(JR,JD) = .TRUE.
                IF (JD.EQ.1) INDICE(JR) = ITIDLEN
              ENDIF
            ENDDO
          ENDDO

        ENDIF

!       If you are here, the file have not been totally scanned, GOTO 9999 ....
        GOTO 9999

!       But if you are here, the file is scanned and cleared up ....
 8888   CONTINUE

        WRITE(UNIT=NULOUT,
     &  FMT='('' NUMBER OF ARTICLES CANCELLED :'',I4,'' , UNUSED :'',I4,
     &  '' ,  READ :'',I4)') ICANCL,IKEPT,ITIDLEN


!        2.4 REPLACING MISSING ARTICLES

        IREPL = 0
        DO JR=1,3
! The article is missing and can be replaced
          IF (.NOT.LLPRES(JR,0) .AND. LLPRES(JR,1)) THEN

            IREPL = IREPL + 1
            ITIDLEN = ITIDLEN + 1
            ZABST(ITIDLEN) = ZTIMER(JR,0)
            DO JX=1,NXTIDE
              DO JK=1,NVMODT
                ZTIDE(JK,JX,ITIDLEN) = ZTIDE(JK,JX,INDICE(JR))
              ENDDO
            ENDDO

            WRITE(UNIT=NULOUT,
     &       FMT='('' THE ARTICLE AT -'',I2,''H IS MISSING,'',
     &       '' BUT REPLACED BY THE ARTICLE AT -'',I2,''H.'')')
     &       JR*6,JR*6+24
            WRITE(UNIT=CLWARN,
     &       FMT='(''TIDAL DATA AT -'',I2,''H MISSING & REPLACED !'')')
     &       JR*6
            WRITE(NULERR,*) CLWARN

! The article is missing and can't be replaced
          ELSEIF (.NOT.LLPRES(JR,0) .AND. .NOT.LLPRES(JR,1)) THEN

            WRITE(UNIT=NULOUT,
     &       FMT='('' THE ARTICLE AT -'',I2,''H IS MISSING,'',
     &       '' BUT CANNOT BE REPLACED.'')')
     &       JR*6
            WRITE(UNIT=CLWARN,
     &       FMT='(''TIDAL DATA AT -'',I2,''H MISSING !'')') JR*6
            WRITE(NULERR,*) CLWARN

          ENDIF
        ENDDO

        WRITE(UNIT=NULOUT,
     &  FMT='('' NUMBER OF ARTICLES REPLACED :'',I4,'' , AVAILABLE :'',
     &  I4)') IREPL,ITIDLEN


! ----------------------------------------------------------------------

!        3.  THE ACCEPTABLE DATA IN THE TIDAL FILE :
!            --> HAVE JUST BEEN READ    ON  "NTIDE"  UNIT  (YOMLUN).
!            --> HAVE JUST BEEN WRITTEN ON   ZTIDE   ARRAY.
!            --> MUST BE WRITTEN        ON   "TIDE"  ARRAY (YOMNMI).
!            -------------------------------------------------------


!  At this stage :
!  -> there is ITIDLEN cycles in the array ZTIDE.
!  -> they are not ordered by increasing absolute time.
!  -> it is not checked that there is no hole in the time series (adjacent data)

!         3.1 THE TIME DATA ARE REODERED BY INCREASING ABSOLUTE TIME
!       After XUTRII, the addresses of the elements of ZABST(JD) with increasing
!       order of time are in INDEX(JS) :
        CALL XUTRII(ITIDLEN,ZABST,INDEX)

!         3.2 SEARCH FOR THE LENGTH OF THE TIME SERIES WHICH
!             --> IS ORDERED IN INCREASING TIME
!             --> FINISHES AT ZTIMAX
!             --> IS WITHOUT HOLE
        ILAST = -999
!       Search for the address corresponding to  "ZTIMAX-6h", with a possible
!       error of 120s (the function RTIME of FCTTIM is a real value)
        ZTIMJ1 = ZTIMAX - 6.*3600. - 120.
        ZTIMJ2 = ZTIMAX - 6.*3600. + 120.
        DO JD=ITIDLEN,1,-1
          IF(  ( ZABST(INDEX(JD)) .GT. ZTIMJ1 ) .AND.
     &     ( ZABST(INDEX(JD)) .LT. ZTIMJ2 ) ) THEN
            ILAST = JD
            GOTO 3215
          ENDIF
        ENDDO
 3215   CONTINUE

!       Now, ZABST(INDEX(ILAST)) corresponds to the cycle that precede ZTIMAX.
!       But if  ILAST = -999,  this mean that there is no preceding cycles.
!       Search for the preceding series of data without missing values :
        IF (ILAST.EQ.-999) THEN
          IBEGIN = -999
        ELSE
          IBEGIN = ILAST
          DO J=ILAST,1,-1
            ZTIMJ1 = ZTIMAX - (ILAST-J+1)*6.*3600. - 120.
            ZTIMJ2 = ZTIMAX - (ILAST-J+1)*6.*3600. + 120.
            IF(  ( ZABST(INDEX(J)) .GT. ZTIMJ1 )  .AND.
     &       ( ZABST(INDEX(J)) .LT. ZTIMJ2 ) ) THEN
!           yes, the preceding cycle exist :
              IBEGIN = J
            ELSE
!           no, the preceding cycle does not exist :
              GOTO 3225
            ENDIF
          ENDDO
 3225     CONTINUE
        ENDIF

!         3.3 THE ARRAY "TIDE" OF YOMNMI CAN NOW BE SET UP.

!     If  IBEGIN=ILAST=-999 :
!            there is no data available from the unit NTIDE.
!            Only the article of the present RUN will be
!            written in MOPRJ and UPDTIDE in TIDE(..., NTIDLEN ),
!            with  NTIDLEN = 1, and on the unit NTIDE, respectively.
!     Otherwise :
!            the data from INDEX(IBEGIN) to INDEX(ILAST) must be written
!            in  TIDE(..., 1 )  to  TIDE(..., NTIDLEN-1 ),
!            with   NTIDLEN = ILAST-IBEGIN+2.
!            The article of the present RUN will be
!            written in MOPRJ and UPDTIDE,  in TIDE(..., NTIDLEN )
!            and on the unit NTIDE, respectively.


        IF( ILAST .EQ. -999 ) THEN
          NTIDLEN = 1
          WRITE(UNIT=NULOUT,
     &    FMT='(''  THERE IS NO DATA AVAILABLE IN THE TIDAL FILE '',
     &    A8)') CLNTIDE
          WRITE(UNIT=CLWARN,FMT='(''NO DATA AVAILABLE IN NTIDE !'')')
          WRITE(NULERR,*) CLWARN
        ELSE
          NTIDLEN = ILAST-IBEGIN+2
          IXLEN=NXTIDE
          ICYCLE=0
          DO J=IBEGIN,ILAST
            ICYCLE=ICYCLE+1
            DO JV=1,NVMODT
              DO JX=1,IXLEN
                TIDE ( JV , JX ,  ICYCLE  ) =  ZTIDE( JV , JX , 
     &           INDEX(J) )
              ENDDO
            ENDDO
          ENDDO
          WRITE(UNIT=NULOUT,
     &    FMT='(''  THE DATA AVAILABLE IN THE TIDAL FILE '',A8,
     &    ''ARE WRITTEN ON THE ARRAY TIDE OF YOMNMI;'')') CLNTIDE
          WRITE(UNIT=NULOUT,
     &    FMT='(''  THERE WILL BE A CONTINUOUS SERIE OF '',I3,
     &    '' ARTICLES IN THE ARRAY TIDE.'')') NTIDLEN
        ENDIF


        WRITE(UNIT=NULOUT,
     &  FMT='('' **************************************************'',
     &  ''** SUTIDE *****************************************'',/)')

! ----------------------------------------------------------------------

      ELSE

! For the Message Passing version only one PE reads the tidal file

        LLREADTIDAL= .NOT.LMESSP.OR.
     &   (LMESSP.AND.NPROCM(1).EQ.MYSETA.AND.NVMODIST(1,NPROCB).EQ.1)
        IF (LLREADTIDAL) THEN
          CALL PBOPEN(IUNITTD,CNMTIDE,'r',IRET)
          IF(IRET.NE.0) THEN
            WRITE(NULOUT,'(A,I2)')
     &       'SUTIDE: PROBLEM IN PBOPEN, IRET=',IRET
            CALL ABOR1('SUTIDE: PROBLEM IN PBOPEN')
          ENDIF
          ILENBYT = 25320
          CALL PBREAD(IUNITTD,IGRIB,ILENBYT,IRET)
          IF(IRET.GE.0) THEN
            ILONS=IRET/NINTLEN
          ELSE      
            WRITE(NULOUT,'(A,I2)')
     &       'SUTIDE: PROBLEM IN PBREAD, IRET=',IRET
            CALL ABOR1('SUTIDE: PROBLEM IN PBREAD')
          ENDIF   

!              DECODE PSEUDO GRIB
!              ------------------
          ILENCH = 8
          ILENRE = NVMOD*8*(NTIDL+1)*4*NTIDMAX
          ILENIN = 30
          IBYTE  = 3
          ILENLO = 2
          IBIT   = NINTLEN*8
          CALL DECOPS('TIDE',CLBL0,ILENCH,TIDE,ILENRE,IIDAT,ILENIN,
     &     IBYTE,LLDAT,ILENLO,IBLO1,IGRIB,ILONS,IJLENCH,
     &     IJLENFR,IJLENIN,IJLENLG,IRSERV,IBIT,IWORD,IERR)
          IWORD=IWORD*NINTLEN/NREALEN

          CALL PBCLOSE(IUNITTD,IRET)
          IF(IRET.NE.0) THEN
            WRITE(NULOUT,'(A,I2)')
     &       'SUTIDE: PROBLEM IN PBCLOSE, IRET=',IRET
            CALL ABOR1('SUTIDE: PROBLEM IN PBCLOSE')
          ENDIF   

!        Make sure that this is an "IFS" tidal file:

          IF (IIDAT(3).NE.1994) THEN
            WRITE(NULOUT,'(A)')
     &       'TRYING TO USE AN UNCONVERTED SPM TIDAL FILE'       
            CALL ABOR1('TRYING TO USE AN UNCONVERTED SPM TIDAL FILE')
          ENDIF
        ENDIF   

! Distribute tidal array to the PE's that require it (Message Passing)

        IF (LMESSP.AND.NPROC.GT.1) CALL COMTIDE(TIDE,+1)

        WRITE(UNIT=NULOUT,
     &   FMT='('' **************************************************'',
     &   ''** SUTIDE *****************************************'',/)')

      ENDIF

! ----------------------------------------------------------------------

      RETURN
      END SUBROUTINE SUTIDE
