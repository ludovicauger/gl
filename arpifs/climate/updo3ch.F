      SUBROUTINE UPDO3CH

!**** *UPDO3CH*

!     PURPOSE.
!     --------

!     Updates the climatological O3 data for the parametrization 
!     of ozone chemistry

!**   INTERFACE.
!     ----------

!     CALL UPDO3CH

!     METHOD.
!     -------

!     Reads the monthly values of the 7 ozone chemistry fields.
!     For a given day, the value is interpolated linearly between the 15th
!     of the nearest months. Values for all months are on unit NULCL1.

!     EXTERNALS.
!     ----------

!     UPDCAL

!     AUTHORS.
!     --------

!       A. UNTCH (ECMWF) APR 96. (based on routines UPDCLI by M. DEQUE
!                                 and UPDCLIE by P. VITERBO)
!     MODIFICATIONS.
!     --------------
!       A. UNTCH   15.10.96 :  Changed reading of chemistry data
!       L. ISAKSEN 18.10.96 :  Adapted for message passing



      USE YOMDIM   , ONLY : NDGL     ,NFLEVG
      USE YOMLUN   , ONLY : NULOUT   ,NUO3CH1  ,NUO3CH2
      USE YOMGEM   , ONLY : NLOEN    ,NSTTYP
      USE YOMCST   , ONLY : RDAY
      USE YOMDPHY  , ONLY : NTOZ2D   ,NTOZ3D
      USE YOMCT0   , ONLY : CNMEXP   ,NPROC
      USE YOMRIP   , ONLY : NINDAT   ,NSTADD
      USE YOMOZOSM , ONLY : TOZ2D    ,TOZ3DB
      USE YOMTAG   , ONLY : MTAGOZON
      USE YOMMP    , ONLY : NPRCIDS  ,MYPROC   ,MYSENDG
      USE YOMMPI   , ONLY : MREALT

      IMPLICIT LOGICAL(L)


      REAL ZFLD1(NDGL,NFLEVG), ZFLD2(NDGL,NFLEVG)
      INTEGER ILMOIS(12)
      CHARACTER CLNOMF*14,CXID*4
#include "fcttim.h"


!*     1. SETTING CONSTANT VALUES.
!     ---------------------------


!*    1.1 Calendar

      IJ0=NDD(NINDAT)
      IM0=NMM(NINDAT)
      IA0=NCCAA(NINDAT)
      CALL UPDCAL(IJ0,IM0,IA0,NSTADD,IJOUR,IMOIS,IAN,ILMOIS,NULOUT)
      IF(IJOUR.GE.15)THEN
        IMT1=IMOIS
        IMT2=1+MOD(IMOIS,12)
        IJT1=15
        IJT2=15+ILMOIS(IMT1)
        IYT1=IAN
        IF (IMT2.EQ.1) THEN
          IYT2=IAN+1
        ELSE
          IYT2=IAN
        ENDIF
      ELSE
        IMT1=1+MOD(IMOIS+10,12)
        IMT2=IMOIS
        IJT1=15-ILMOIS(IMT1)
        IJT2=15
        IF (IMT1.EQ.12) THEN
          IYT1=IAN-1
        ELSE
          IYT1=IAN
        ENDIF
        IYT2=IAN
      ENDIF

      WRITE(NULOUT,*) ' UPDO3CH: IJOUR=',IJOUR,' IMOIS=',IMOIS
     &                ,' IAN=',IAN
      WRITE(NULOUT,*) ' UPDO3CH: IMT1=',IMT1,' IMT2=',IMT2


! WEIGHTS FOR TIME INTERPOLATION

      ZPOID1=REAL(IJT2-IJOUR)/REAL(IJT2-IJT1)
      ZPOID2=1.-ZPOID1
      WRITE(NULOUT,*) ' ZPOID1=',ZPOID1,' ZPOID2=',ZPOID2


      IOMASTER=MIN(1,NPROC)
      IF(MYPROC.EQ.IOMASTER) THEN
!*
!       2. READING MONTHLY VALUES AND TIME INTERPOLATION 
!       ------------------------------------------------


!*      2.1 OPEN CLIMATE FILE MONTH 1

        CXID=CNMEXP(1:4)

        WRITE(UNIT=NULOUT,FMT='(A)') ' READ O3 CHEM. FIELDS '
        WRITE(UNIT=CLNOMF,FMT='(''O3CHEM'',I2.2,''_'',A4)')IMT1,CXID
        WRITE(UNIT=NULOUT,FMT='(A,A)')
     &      ' INITIAL DATA FOR MONTH 1 TO BE READ FROM FILE ',CLNOMF

        OPEN(NUO3CH1,FILE=CLNOMF,FORM='UNFORMATTED',STATUS='OLD')
        READ(NUO3CH1) IMONTH1 
        READ(NUO3CH1) IPNCH1

!*      2.2 OPEN CLIMATE FILE MONTH 2

        WRITE(UNIT=CLNOMF,FMT='(''O3CHEM'',I2.2,''_'',A4)')IMT2,CXID
        WRITE(UNIT=NULOUT,FMT='(A,A)')
     &      ' INITIAL DATA FOR MONTH 2 TO BE READ FROM FILE ',CLNOMF

        OPEN(NUO3CH2,FILE=CLNOMF,FORM='UNFORMATTED',STATUS='OLD')
        READ(NUO3CH2) IMONTH2 
        READ(NUO3CH2) IPNCH2

        WRITE(NULOUT,*) ' UPDO3CH: IMONTH1=',IMONTH1,' IMT1=',IMT1
        WRITE(NULOUT,*) ' UPDO3CH: IMONTH2=',IMONTH2,' IMT2=',IMT2
        IF(IPNCH2.NE.IPNCH1) THEN
          CALL ABOR1(' UPDO3CH: IPNCH2.NE.IPNCH1')
        ENDIF


!*      2.3 READ THE FIELDS FOR MONTH 1 AND MONTH 2

!    LOOP OVER FIELDS
        DO JCH=1,IPNCH1

! MONTH 1

          READ(NUO3CH1)ICHF1,ILEVF1,ILATF1
          WRITE(NULOUT,FMT='('' ICHF1'',I3,'' ILEVF1'',I3,'' ILATF1'',I4
     &                          )')  ICHF1,ILEVF1,ILATF1

          READ(NUO3CH1)


! MONTH 2

          READ(NUO3CH2)ICHF2,ILEVF2,ILATF2
          WRITE(NULOUT,FMT='('' ICHF2'',I3,'' ILEVF2'',I3,'' ILATF2'',I4
     &                        )')  ICHF2,ILEVF2,ILATF2

          READ(NUO3CH2)

! CHECKING FOR CONSISTENCY
          IF(ICHF2.NE.ICHF1.OR.ICHF1.NE.JCH) THEN
            CALL ABOR1(' UPDO3CH: ICHF2.NE.ICHF1.OR.ICHF1.NE.JCH')
          ELSEIF (ILEVF2.NE.ILEVF1.OR.ILEVF1.NE.NFLEVG) THEN 
            CALL ABOR1(' UPDO3CH: ILEVF2.NE.ILEVF1.OR.ILEVF1.NE.NFLEVG')
          ELSEIF (ILATF2.NE.ILATF1.OR.ILATF1.NE.NDGL) THEN 
            CALL ABOR1(' UPDO3CH: ILATF2.NE.ILATF1.OR.ILATF1.NE.NDGL')
          ENDIF

          DO JLEV=1,ILEVF1
            READ (NUO3CH1)(ZFLD1(JJ,JLEV),JJ=1,ILATF1)
            READ (NUO3CH2)(ZFLD2(JJ,JLEV),JJ=1,ILATF2)

!  TIME INTERPOLATION AND WRITING TO COMMON YOMOZOSM

            ICH=(ICHF1-1)*ILEVF1+JLEV
            IF(NTOZ3D.EQ.1)THEN
!  FULL 3D COMMON
! THIS VERSION IS NOT ADAPTED FOR MESSAGE PASSING 
              INDEX=0
              DO JGL=1,NDGL
                TOZ3DB(1,ICH,JGL)=ZFLD1(JGL,JLEV)*ZPOID1
     &           + ZFLD2(JGL,JLEV)*ZPOID2
                DO JLON=2,NLOEN(JGL)
                  TOZ3DB(JLON,ICH,JGL)=TOZ3DB(1,ICH,JGL)
                ENDDO
                TOZ3DB(0,ICH,JGL)=TOZ3DB(NLOEN(JGL),ICH,JGL)
                TOZ3DB(NLOEN(JGL)+1,ICH,JGL)=TOZ3DB(1,ICH,JGL)
                TOZ3DB(NLOEN(JGL)+2,ICH,JGL)=TOZ3DB(2,ICH,JGL)
              ENDDO
            ENDIF

            IF(NTOZ2D.EQ.1)THEN
!  LATITUDExLEVEL COMMON 
!  ADAPTED FOR MESSAGE PASSING
              IF(NSTTYP.NE.1) THEN
                WRITE(NULOUT,FMT='('' OZONE INCONSISTENCY: 
     &              NTOZ2D='',I4,'' NSTTYP = '',I4)')NTOZ2D,NSTTYP
                CALL ABOR1('UPDO3CH: ABOR1 CALLED')
              ENDIF
              DO JGL=1,NDGL
                TOZ2D(ICH,JGL)=ZFLD1(JGL,JLEV)*ZPOID1 
     &                       + ZFLD2(JGL,JLEV)*ZPOID2
              ENDDO
            ENDIF


! END LOOP OVER LEVELS
          ENDDO
! END LOOP OVER FIELDS
        ENDDO

!*    2.4 CLOSE CLIMATE FILES

        CLOSE(NUO3CH1)
        CLOSE(NUO3CH2)
      ENDIF

!*    2.5 DISTRIBUTION OF FIELDS FROM IOMASTER TO ALL OTHER PE'S

      ISIZE=SIZE(TOZ2D)
      IF(NPROC.GT.1) THEN
        ITAG1=MTAGOZON
        IF(MYPROC.EQ.IOMASTER) THEN

          DO JROC=1,NPROC-1
            IROC=MYSENDG(JROC)
            CALL MPE_SEND(TOZ2D,ISIZE,MREALT,NPRCIDS(IROC),ITAG1,0,0,
     &                 0,IERR)
            IF (IERR.LT.0) CALL ABOR1(' UPDO3CH: ERROR IN MPE_SEND')
          ENDDO
        ELSE
          CALL MPE_RECV(TOZ2D,ISIZE,MREALT,NPRCIDS(IOMASTER),ITAG1,0,
     &       0,0,IMSGLEN,ISENDR,ITAGR,IERR)
          IF (IERR.LT.0) CALL ABOR1(' UPDO3CH : ERROR IN MPE_RECV')
          IF (IMSGLEN.NE.ISIZE) CALL ABOR1(' UPDO3CH : '//
     &      ' RECEIVED MESSAGE LENGTH OF WRONG SIZE')
        ENDIF
      ENDIF

      RETURN
      END SUBROUTINE UPDO3CH
