      SUBROUTINE UPDCLIESM

!**** *UPDCLIESM*

!     PURPOSE.
!     --------

!     Updates the climatological data

!**   INTERFACE.
!     ----------

!     CALL UPDCLIESM

!     METHOD.
!     -------

!     Reads the monthly values of SST.
!     For a given day, the value is interpolated linearly between the 15th
!     of the nearest months. Values for all months are on unit NULCL1.
!     Special care is taken when transition between sea and sea-ice occurs.

!     EXTERNALS.
!     ----------

!     UPDCAL
!     SC2RDG
!     SC2WRG

!     AUTHORS.
!     --------

!         P. VITERBO (ECMWF) APR 94.  (based on M. DEQUE  routine UPDCLISM)

!     MODIFICATIONS.
!     --------------

!         P. VITERBO (ECMWF) MAR 95.  (OPTION OF NO TIME INTERPOLATION OF
!                                      SST ADDED)
!         T.Stockdale  24.08.95   OASIS coupling with unformatted i/o
!         G.Mozdzynski 19.03.96   support distributed memory


      USE YOMMSC   , ONLY : NINTLEN
      USE YOMDIM   , ONLY : NDGL     ,NDGSA    ,NDGEN    ,NDLON    ,
     &            NDLSM    ,NFLEV    ,NPROMA
      USE YOMLUN   , ONLY : NULOUT   ,NULCO
      USE YOMGEM   , ONLY : NLOEN
      USE YOMCST   , ONLY : RDAY     ,R
      USE YOEVDF   , ONLY : RTFREEZ
      USE YOMDPHY  , ONLY : NGP
      USE YOMCT0   , ONLY : CNMEXP   ,LIOGPP   ,LRPOLE   ,LMESSP
      USE YOMMCC   , ONLY : LMCC04   ,LMCCIEC
      USE YOMRIP   , ONLY : NINDAT   ,NSTADD
      USE YOMGPPB  , ONLY : NLENGPPB ,GPPBUF   ,NSTAGPPB
      USE YOMSC2   , ONLY : NSLBCT   ,NSTABUF  ,NCIST    ,NCIEND   ,
     &            NSLBR
      USE YOMIOS   , ONLY : NIOGPP   ,NBLIOGP  ,NIOBFGP  ,NPCKFGP  ,
     &            NEXPBGP
      USE PTRGP0   , ONLY : MTSLNU0  ,MTRENU0
      USE PTRGP9   , ONLY : MTSLNU9  ,MTRENU9
      USE PTRGPD   , ONLY : MVFITM

      IMPLICIT LOGICAL(L)

      INTEGER IGRIG(NDLON*NDGL)
      INTEGER   ISEC0(2),ISEC1(60),ISEC2(22+(NDGEN-NDGSA+1)),
     &          ISEC3(2),ISEC4(42)
      REAL      ZSEC2(10+2*(NFLEV+1)),ZSEC3(2)
      REAL ZREAL(NDLON*(NDGL+2))
      REAL ZSST(NDLON,NDGL), ZICE(NDLON,NDGL)
      REAL ZFIELD(0:NDLSM,2,NDGSA:NDGEN)
      REAL ZGP (NPROMA,NGP)
      LOGICAL LLICEO(0:NDLSM),LLICEN(0:NDLSM)
      INTEGER ILMOIS(12),IDATEF(11)
      CHARACTER CLNOMF*13
#include "fcttim.h"

      INTERFACE
#include "sc2rdg.h"
#include "sc2wrg.h"
      END INTERFACE

!*
!     1. SETTING CONSTANT VALUES.
!     ---------------------------
!*    1.1 Calendar

      IJ0=NDD(NINDAT)
      IM0=NMM(NINDAT)
      IA0=NCCAA(NINDAT)
      CALL UPDCAL(IJ0,IM0,IA0,NSTADD,IJOUR,IMOIS,IAN,ILMOIS,NULOUT)
      IF(IJOUR.GT.15)THEN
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

!*    1.2 IO Scheme

      IF(LIOGPP) THEN
        IMAXRECS=NDGEN-NDGSA+1
        IREADS=0
        CALL MIOBUFR(NIOGPP,NIOBFGP,ZDUM,ZDUM,NBLIOGP)
        CALL MIOSREC(NIOGPP,IREADS,0,IMAXRECS,0,0)
      ENDIF

!*
!     2. READING MONTHLY VALUES.
!     --------------------------


!*    2.1 OPEN CLIMATE FILE

      ZFIELD(:,:,:)=0.0
      IF(.NOT.LMCC04) THEN

        CLNOMF='ICMCL'//CNMEXP(1:4)//'INIT'
        WRITE(UNIT=NULOUT,FMT='(A)') ' READ CLIMATE FIELDS FROM GRIB '
        WRITE(UNIT=NULOUT,FMT='(A,A)')
     &    ' INITIAL DATA TO BE READ FROM FILE ',CLNOMF
        CALL PBOPEN(IUNITGG,CLNOMF,'r',IRET)
        IF(IRET.NE.0) THEN
          WRITE(NULOUT,'(A,I2)')
     &      'UPDCLIESM: PROBLEM IN PBOPEN, IRET=',IRET
          CALL ABOR1('UPDCLIESM: PROBLEM IN PBOPEN')
        ENDIF
      

!*    2.2 READ, DECODE AND SELECT THE FIELDS

        ILENGG=NDLON*NDGL
        ILENBYT=NINTLEN*ILENGG
        ILENV=2*(NFLEV+1)
        DO JFLD=1,1000
          CALL PBGRIB(IUNITGG,IGRIG,ILENBYT,ILONG,IRET)
          IF(IRET.EQ.0) THEN
            ILONG=ILONG/NINTLEN
          ELSEIF(IRET.EQ.-1) THEN
            GO TO 228
          ELSE      
            WRITE(NULOUT,'(A,I2)')
     &        'UPDCLIESM: PROBLEM IN PBGRIB, IRET=',IRET
            CALL ABOR1('UPDCLIESM: PROBLEM IN PBGRIB')
          ENDIF   
          CALL GRIBEX(ISEC0,ISEC1,ISEC2,ZSEC2,ISEC3,ZSEC3,ISEC4,
     &      ZREAL,ILENGG,IGRIG,ILONG,IWORD,'D',IERR)
          ICCYY=100*(ISEC1(21)-1)+ISEC1(10)
          IMM=ISEC1(11)
          IDD=ISEC1(12)
          IF (LMCCIEC) THEN
            IF (ICCYY.EQ.IYT1.AND.IMM.EQ.IMT1) THEN
              INDEX=0
              DO JGL=1,NDGL
                DO JLON=1,NLOEN(JGL)
                  INDEX=INDEX+1
                  ZFIELD(JLON,1,JGL) = ZREAL(INDEX)
                ENDDO
              ENDDO
              WRITE(NULOUT,
     &          '(" SST FOR ",I4,I2,"00 READ FROM CLIMATE FILE")')
     &          ICCYY,IMM
            ELSEIF (ICCYY.EQ.IYT2.AND.IMM.EQ.IMT2) THEN
              INDEX=0
              DO JGL=1,NDGL
                DO JLON=1,NLOEN(JGL)
                  INDEX=INDEX+1
                  ZFIELD(JLON,2,JGL) = ZREAL(INDEX)
                ENDDO
              ENDDO
              WRITE(NULOUT,
     &          '(" SST FOR ",I4,I2,"00 READ FROM CLIMATE FILE")')
     &          ICCYY,IMM
              GO TO 228
            ENDIF
          ELSE
            IJULCLI=RJUDAT(ICCYY,IMM,IDD)
            IJULCUR=RJUDAT(IAN,IMOIS,IJOUR)
            IF (IJULCLI.LE.IJULCUR) THEN
              INDEX=0
              DO JGL=1,NDGL
                DO JLON=1,NLOEN(JGL)
                  INDEX=INDEX+1
                  ZFIELD(JLON,1,JGL) = ZREAL(INDEX)
                ENDDO
              ENDDO
              WRITE(NULOUT,
     &          '(" SST FOR ",I4,I2,I2," READ FROM CLIMATE FILE")')
     &          ICCYY,IMM,IDD
            ELSE
              INDEX=0
              DO JGL=1,NDGL
                DO JLON=1,NLOEN(JGL)
                  INDEX=INDEX+1
                  ZFIELD(JLON,2,JGL) = ZFIELD(JLON,1,JGL)
                ENDDO
              ENDDO
              WRITE(NULOUT,'(" NOTHING ELSE TO DO")')
              GO TO 228
            ENDIF
          ENDIF
        ENDDO
 228    CONTINUE

!*    2.3 CLOSE CLIMATE FILE

        CALL PBCLOSE(IUNITGG,IRET)
        IF(IRET.NE.0) THEN
          WRITE(NULOUT,'(A,I2)')
     &     'UPDCLIESM: PROBLEM IN PBCLOSE, IRET=',IRET
          CALL ABOR1('UPDCLIESM: PROBLEM IN PBCLOSE')
        ENDIF   

!*    2.4  Read SST and ice mask from Coupler

!      OASIS convention (see sstcli.f) is to set ice mask as follows:
!        2.0  for newly formed ice (during the last day)
!        1.0  for old ice
!        0.0  for no ice

      ELSEIF(LMCC04) THEN
        OPEN(UNIT=NULCO,FILE='sstatmos',FORM='UNFORMATTED',
     &       POSITION='REWIND')
        READ(NULCO) ZSST, ZICE
        CLOSE(NULCO)
        DO JGL=1,NDGL
          DO JLON=1,NLOEN(JGL)
            ZFIELD(JLON,1,JGL)=ZSST(JLON,JGL)
            ZFIELD(JLON,2,JGL)=ZICE(JLON,JGL)
          ENDDO
        ENDDO
      ENDIF

!*    2.7 Field extension to the poles

      LLPOLE=LRPOLE.AND.NDGSA.LT.0
      DO JF=1,2
        DO JGL=1,NDGL
          ZFIELD(0,JF,JGL)=ZFIELD(NLOEN(JGL),JF,JGL)
          ZFIELD(NLOEN(JGL)+1,JF,JGL)=ZFIELD(1,JF,JGL)
          ZFIELD(NLOEN(JGL)+2,JF,JGL)=ZFIELD(2,JF,JGL)
        ENDDO
      ENDDO
      IF(LLPOLE) THEN
        DO JF=1,2
          ZNP=0.0
          ZSP=0.0
          DO JLON=1,NLOEN(1)
            ZNP=ZNP+ZFIELD(JLON,JF,1)/NLOEN(1)
            ZSP=ZSP+ZFIELD(JLON,JF,NDGL)/NLOEN(1)
          ENDDO
          DO JLON=0,NLOEN(1)+2
            ZFIELD(JLON,JF,0)=ZNP
            ZFIELD(JLON,JF,NDGL+1)=ZSP
          ENDDO
        ENDDO
      ENDIF

!*
!     3. TIME INTERPOLATION.
!     ----------------------


      IF (LMCCIEC) THEN
        ZPOID1=REAL(IJT2-IJOUR)/REAL(IJT2-IJT1)
        ZPOID2=1.-ZPOID1
      ELSE
        ZPOID1=1.
        ZPOID2=0.
      ENDIF

      DO JJPCT=NDGSA,NSLBR
        IF(NSLBCT(3,JJPCT).EQ.1) THEN

!*    3.1   Reads the buffers

          IPCT=JJPCT
          IGPTSK=1
          IGL1=NSLBCT(1,IPCT)
          IGL2=NSLBCT(2,IPCT)
          IF(LLPOLE) THEN
            IGLST=MAX(0,IGL1)
            IGLEN=MIN(NDGL+1,IGL2)
          ELSE
            IGLST=MAX(1,IGL1)
            IGLEN=MIN(NDGL,IGL2)
          ENDIF
          IST  = NCIST(IGLST)
          IEND = NCIEND(IGLEN)
          CALL SC2RDG(NPROMA,IPCT,NGP,NIOGPP,NDGSA,
     &      GPPBUF,NLENGPPB,NSTAGPPB(IPCT),1,LIOGPP,
     &      IST,IEND,NPCKFGP,NEXPBGP,ZGP)


!*    3.3   Updates SST (sea) and implicit sea-ice mask

!       For OASIS coupling, set surface temperature to RTFREEZ-0.1
!     for newly formed ice, as specified by ice mask. This might be very
!     different to the temperature specified in the SST field.


          IROF1=NSTABUF(IGLST)-1
          IROF2=NSTABUF(IGLST)-1
          DO JGL =IGLST,IGLEN

!    DEFINE LOGICALS FOR OLD AND NEW SEA-ICE

            DO JLON=0,NLOEN(JGL)+2
              IROF1=IROF1+1
              IF(ZGP(IROF1,MVFITM).LE.0.5)THEN
!    SEA OR SEA-ICE
                IF(LMCC04) THEN
                  LLICEO(JLON)=ZGP(IROF1,MTRENU0).LE.RTFREEZ
                  LLICEN(JLON)=ZFIELD(JLON,2,JGL).GT.0.5
                ELSE
                  ZTS=ZFIELD(JLON,1,JGL)*ZPOID1
     &               +ZFIELD(JLON,2,JGL)*ZPOID2
                  LLICEO(JLON)=ZGP(IROF1,MTRENU0).LE.RTFREEZ
                  LLICEN(JLON)=ZTS.LE.RTFREEZ
                ENDIF
              ELSE
                LLICEO(JLON)=.FALSE.
                LLICEN(JLON)=.FALSE.
              ENDIF
            ENDDO
            DO JLON=0,NLOEN(JGL)+2
              IROF2=IROF2+1
              IF(ZGP(IROF2,MVFITM).LE.0.5)THEN
!    SEA OR SEA-ICE
                IF(LMCC04) THEN
                  ZTS=ZFIELD(JLON,1,JGL)
                  IF(LLICEN(JLON)) ZTS=RTFREEZ-0.1
                ELSE
                  ZTS=ZFIELD(JLON,1,JGL)*ZPOID1
     &               +ZFIELD(JLON,2,JGL)*ZPOID2
                ENDIF
                IF (.NOT.(LLICEN(JLON).AND.LLICEO(JLON))) THEN
!    SEA TO SEA OR SEA TO SEA-ICE OR SEA-ICE TO SEA
                  ZGP(IROF2,MTRENU0)    =ZTS
                  ZGP(IROF2,MTSLNU0-1+1)=ZGP(IROF2,MTRENU0)
                  ZGP(IROF2,MTSLNU0-1+2)=ZGP(IROF2,MTRENU0)
                  ZGP(IROF2,MTSLNU0-1+3)=ZGP(IROF2,MTRENU0)
                  ZGP(IROF2,MTSLNU0-1+4)=ZGP(IROF2,MTRENU0)

                  ZGP(IROF2,MTRENU9)    =ZGP(IROF2,MTRENU0)
                  ZGP(IROF2,MTSLNU9-1+1)=ZGP(IROF2,MTRENU0)
                  ZGP(IROF2,MTSLNU9-1+2)=ZGP(IROF2,MTRENU0)
                  ZGP(IROF2,MTSLNU9-1+3)=ZGP(IROF2,MTRENU0)
                  ZGP(IROF2,MTSLNU9-1+4)=ZGP(IROF2,MTRENU0)
                ENDIF
              ENDIF
            ENDDO
          ENDDO

!*    3.4   Writes the buffers


          CALL SC2WRG(NPROMA,IPCT,NGP,NIOGPP,NDGSA,
     &      GPPBUF,NLENGPPB,NSTAGPPB(IPCT),1,LIOGPP,
     &      IST,IEND,NPCKFGP,NEXPBGP,ZGP)
        ENDIF
      ENDDO

      RETURN
      END SUBROUTINE UPDCLIESM
