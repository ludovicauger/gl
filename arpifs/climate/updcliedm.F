      SUBROUTINE UPDCLIEDM

!**** *UPDCLIEDM*

!     PURPOSE.
!     --------

!     Updates the climatological data (distributed memory version)

!**   INTERFACE.
!     ----------

!     CALL UPDCLIEDM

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

!         P. VITERBO (ECMWF) APR 94.  (based on M. DEQUE  routine UPDCLI)

!     MODIFICATIONS.
!     --------------

!         P. VITERBO (ECMWF) MAR 95.  (OPTION OF NO TIME INTERPOLATION OF
!                                      SST ADDED)
!         T.Stockdale  24.08.95   OASIS coupling with unformatted i/o
!         G.Mozdzynski 19.03.96   support distributed memory


      USE YOMMSC   , ONLY : NINTLEN
      USE YOMDIM   , ONLY : NDGL     ,NDGSA    ,NDGEN    ,NDLON    ,
     &            NFLEV    ,NPROMA
      USE YOMLUN   , ONLY : NULOUT   ,NULCO
      USE YOMGEM   , ONLY : NGPTOT   ,NGPTOTMX ,NBDYSZ
      USE YOMCST   , ONLY : RDAY     ,R
      USE YOEVDF   , ONLY : RTFREEZ
      USE YOMDPHY  , ONLY : NGP
      USE YOMCT0   , ONLY : CNMEXP   ,LIOGPP
      USE YOMMCC   , ONLY : LMCC04   ,LMCCIEC
      USE YOMRIP   , ONLY : NINDAT   ,NSTADD
      USE YOMGPPB  , ONLY : NLENGPPB ,GPPBUF   ,NSTAGPPB
      USE YOMSC2   , ONLY : NLATPBF
      USE YOMIOS   , ONLY : NIOGPP   ,NBLIOGP  ,NIOBFGP  ,NPCKFGP  ,
     &            NEXPBGP
      USE YOMMP    , ONLY : MYPROC
      USE PTRGP0   , ONLY : MTSLNU0  ,MTRENU0
      USE PTRGP9   , ONLY : MTSLNU9  ,MTRENU9
      USE PTRGPD   , ONLY : MVFITM

      IMPLICIT LOGICAL(L)

      INTEGER IGRIG(NDLON*NDGL)
      INTEGER   ISEC0(2),ISEC1(60),ISEC2(22+(NDGEN-NDGSA+1)),
     &          ISEC3(2),ISEC4(42)
      REAL      ZSEC2(10+2*(NFLEV+1)),ZSEC3(2)
      REAL ZREAL(NBDYSZ)
      REAL ZBUF (NDLON*(NDGL+2))
      REAL ZFLD (NGPTOTMX)
      REAL ZSST(NDLON*NDGL), ZICE(NDLON*NDGL)
      REAL ZFIELD(NBDYSZ,2)
      REAL ZGP (NPROMA,NGP)
      LOGICAL LLICEO(NBDYSZ),LLICEN(NBDYSZ)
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

      ZFIELD(:,:)=0.0
!*****
      IF(.NOT.LMCC04) THEN
!*****

        CLNOMF='ICMCL'//CNMEXP(1:4)//'INIT'
        WRITE(UNIT=NULOUT,FMT='(A)') ' READ CLIMATE FIELDS FROM GRIB '
        WRITE(UNIT=NULOUT,FMT='(A,A)')
     &    ' INITIAL DATA TO BE READ FROM FILE ',CLNOMF


! ONLY PROCESSOR 1 SHOULD DISTRIBUTE 

        IPARAM=1
        ILEVEL=0
        IRCV=1
        CALL PBOPEN(IUNITGG,CLNOMF,'r',IRET)
        IF(IRET.NE.0) THEN
          WRITE(NULOUT,'(A,I2)')
     &      'UPDCLIEDM: PROBLEM IN PBOPEN, IRET=',IRET
          CALL ABOR1('UPDCLIEDM: PROBLEM IN PBOPEN')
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
     &       'UPDCLIEDM: PROBLEM IN PBGRIB, IRET=',IRET
            CALL ABOR1('UPDCLIEDM: PROBLEM IN PBGRIB')
          ENDIF   
          CALL GRIBEX(ISEC0,ISEC1,ISEC2,ZSEC2,ISEC3,ZSEC3,ISEC4,
     &     ZBUF,ILENGG,IGRIG,ILONG,IWORD,'D',IERR)

!        distribute field to nodes

          IF( MYPROC.EQ.IRCV )THEN
            CALL ISNDGPF(ZBUF,ZFLD,IPARAM,ILEVEL)
          ENDIF


! ALL PROCESSORS SHOULD NOW RECEIVE

          CALL IRCVGPF(ZREAL,ZFLD,IPARAM,ILEVEL,IRCV)

          ICCYY=100*(ISEC1(21)-1)+ISEC1(10)
          IMM=ISEC1(11)
          IDD=ISEC1(12)
          IF (LMCCIEC) THEN
            IF (ICCYY.EQ.IYT1.AND.IMM.EQ.IMT1) THEN
              DO JROF=1,NBDYSZ
                ZFIELD(JROF,1) = ZREAL(JROF)
              ENDDO
              WRITE(NULOUT,
     &         '(" SST FOR ",I4,I2,"00 READ FROM CLIMATE FILE")')
     &         ICCYY,IMM
            ELSEIF (ICCYY.EQ.IYT2.AND.IMM.EQ.IMT2) THEN
              DO JROF=1,NBDYSZ
                ZFIELD(JROF,2) = ZREAL(JROF)
              ENDDO
              WRITE(NULOUT,
     &         '(" SST FOR ",I4,I2,"00 READ FROM CLIMATE FILE")')
     &         ICCYY,IMM
              GO TO 228
            ENDIF
          ELSE
            IJULCLI=RJUDAT(ICCYY,IMM,IDD)
            IJULCUR=RJUDAT(IAN,IMOIS,IJOUR)
            IF (IJULCLI.LE.IJULCUR) THEN
              DO JROF=1,NBDYSZ
                ZFIELD(JROF,1) = ZREAL(JROF)
              ENDDO
              WRITE(NULOUT,
     &         '(" SST FOR ",I4,I2,I2," READ FROM CLIMATE FILE")')
     &         ICCYY,IMM,IDD
            ELSE
              DO JROF=1,NBDYSZ
                ZFIELD(JROF,2) = ZFIELD(JROF,1)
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
     &      'UPDCLIEDM: PROBLEM IN PBCLOSE, IRET=',IRET
          CALL ABOR1('UPDCLIEDM: PROBLEM IN PBCLOSE')
        ENDIF   

!*    2.4  Read SST and ice mask from Coupler

!      OASIS convention (see sstcli.f) is to set ice mask as follows:
!        2.0  for newly formed ice (during the last day)
!        1.0  for old ice
!        0.0  for no ice


!*****
      ELSEIF(LMCC04) THEN
!*****

        IRCV=1
        IF( MYPROC.EQ.IRCV )THEN
          OPEN(UNIT=NULCO,FILE='sstatmos',FORM='UNFORMATTED',
     &         POSITION='REWIND')
          READ(NULCO) ZSST, ZICE
          CLOSE(NULCO)
        ENDIF
        ILEVEL=0
        IPARAM=1
        IF( MYPROC.EQ.IRCV )THEN
          CALL ISNDGPF(ZSST,ZFLD,IPARAM,ILEVEL)
        ENDIF
        CALL IRCVGPF(ZFIELD(1,1),ZFLD,IPARAM,ILEVEL,IRCV)
        IPARAM=2
        IF( MYPROC.EQ.IRCV )THEN
          CALL ISNDGPF(ZICE,ZFLD,IPARAM,ILEVEL)
        ENDIF
        CALL IRCVGPF(ZFIELD(1,2),ZFLD,IPARAM,ILEVEL,IRCV)

!*****
      ENDIF
!*****


!*    2.7 Field extension to the poles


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

      DO JSTGLO=1,NGPTOT,NPROMA
        IEND=MIN(NPROMA,NGPTOT-JSTGLO+1)
        IST=1
        IPCT=NLATPBF(1)
        CALL SC2RDG(NPROMA,IPCT,NGP,NIOGPP,NDGSA,
     &    GPPBUF,NLENGPPB,NSTAGPPB(IPCT)+(JSTGLO-1)*NGP,LIOGPP,
     &    IST,IEND,NPCKFGP,NEXPBGP,ZGP)

!    DEFINE LOGICALS FOR OLD AND NEW SEA-ICE

        DO JROF =1,IEND
          IF(ZGP(JROF,MVFITM).LE.0.5)THEN
!    SEA OR SEA-ICE
            IF(LMCC04) THEN
              LLICEO(JROF)=ZGP(JROF,MTRENU0).LE.RTFREEZ
              LLICEN(JROF)=ZFIELD(JSTGLO+JROF-1,2).GT.0.5
            ELSE
              ZTS=ZFIELD(JSTGLO+JROF-1,1)*ZPOID1
     &           +ZFIELD(JSTGLO+JROF-1,2)*ZPOID2
              LLICEO(JROF)=ZGP(JROF,MTRENU0).LE.RTFREEZ
              LLICEN(JROF)=ZTS.LE.RTFREEZ
            ENDIF
          ELSE
            LLICEO(JROF)=.FALSE.
            LLICEN(JROF)=.FALSE.
          ENDIF
        ENDDO
        DO JROF =1,IEND
          IF(ZGP(JROF,MVFITM).LE.0.5)THEN
!    SEA OR SEA-ICE
            IF(LMCC04) THEN
              ZTS=ZFIELD(JSTGLO+JROF-1,1)
              IF(LLICEN(JROF)) ZTS=RTFREEZ-0.1
            ELSE
              ZTS=ZFIELD(JSTGLO+JROF-1,1)*ZPOID1
     &           +ZFIELD(JSTGLO+JROF-1,2)*ZPOID2
            ENDIF
            IF (.NOT.(LLICEN(JROF).AND.LLICEO(JROF))) THEN
!    SEA TO SEA OR SEA TO SEA-ICE OR SEA-ICE TO SEA
              ZGP(JROF,MTRENU0)    =ZTS
              ZGP(JROF,MTSLNU0-1+1)=ZGP(JROF,MTRENU0)
              ZGP(JROF,MTSLNU0-1+2)=ZGP(JROF,MTRENU0)
              ZGP(JROF,MTSLNU0-1+3)=ZGP(JROF,MTRENU0)
              ZGP(JROF,MTSLNU0-1+4)=ZGP(JROF,MTRENU0)

              ZGP(JROF,MTRENU9)    =ZGP(JROF,MTRENU0)
              ZGP(JROF,MTSLNU9-1+1)=ZGP(JROF,MTRENU0)
              ZGP(JROF,MTSLNU9-1+2)=ZGP(JROF,MTRENU0)
              ZGP(JROF,MTSLNU9-1+3)=ZGP(JROF,MTRENU0)
              ZGP(JROF,MTSLNU9-1+4)=ZGP(JROF,MTRENU0)
            ENDIF
          ENDIF
        ENDDO
        CALL SC2WRG(NPROMA,IPCT,NGP,NIOGPP,NDGSA,
     &    GPPBUF,NLENGPPB,NSTAGPPB(IPCT)+(JSTGLO-1)*NGP,LIOGPP,
     &    IST,IEND,NPCKFGP,NEXPBGP,ZGP)
      ENDDO

      RETURN
      END SUBROUTINE UPDCLIEDM
