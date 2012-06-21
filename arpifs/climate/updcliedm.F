      SUBROUTINE UPDCLIEDM(PTSTEP)

!**** *UPDCLIEDM*

!     PURPOSE.
!     --------

!     Updates the climatological data (distributed memory version)

!**   INTERFACE.
!     ----------

!     CALL UPDCLIEDM(PTSTEP)

!        Explicit arguments :
!        --------------------
!        PTSTEP: TIME STEP

!     METHOD.
!     -------

!     Reads the time-varying climate fields (currently SST only).
!     Two options are possible: a) time interpolation (in which the input
!     file contains monthly fields) whereby for a given day, the value is
!     interpolated linearly between the 15th of the nearest months;
!     b) No time interpolation, the most recent fields are used.
!     Values for all months are on unit NUNITC.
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
!         P. Viterbo    6.10.97   Cleaning distributed memory stuff,
!                                 tighter checking of files/options,
!                                 support several fields (instead of SST
!                                 only)

      USE YOEVDF   , ONLY : RTFREEZ
      USE YOMCST   , ONLY : RDAY
      USE YOMCT0   , ONLY : NSTOP    ,CNMEXP   ,LIOGPP   ,LTWOTL
      USE YOMDIM   , ONLY : NDGL     ,NDGSA    ,NDGEN    ,NDGNH    ,
     &            NDLON    ,NFLEV    ,NPROMA
      USE YOMDPHY  , ONLY : NGP
      USE YOMGEM   , ONLY : NGPTOT   ,NGPTOTMX ,NBDYSZ   ,NHTYP    ,
     &            NLOENG
      USE YOMGPPB  , ONLY : NLENGPPB ,GPPBUF   ,NSTAGPPB
      USE YOMIOS   , ONLY : NIOGPP   ,NPCKFGP  ,NEXPBGP
      USE YOMLUN   , ONLY : NULOUT   ,NULCO
      USE YOMMCC   , ONLY : NCLIM    ,NCLIGC   ,NDIFC    ,NJDCR    ,
     &            NP1      ,NP2      ,NUNITC   ,CLIMR    ,LMCC04   ,
     &            LMCCIEC
      USE YOMMP    , ONLY : MYPROC
      USE YOMMSC   , ONLY : NINTLEN
      USE YOMSC2   , ONLY : NLATPBF
      USE YOMRIP   , ONLY : NINDAT   ,NSTADD
      USE PTRGP0   , ONLY : MTSLNU0  ,MTRENU0
      USE PTRGP9   , ONLY : MTSLNU9  ,MTRENU9
      USE PTRGPD   , ONLY : MVFALBF  ,MVFITM

      IMPLICIT LOGICAL(L)

      INTEGER ILMOIS(12),IDM(3)
      INTEGER IINFO(10000,2,NCLIM)
      INTEGER IGRIG(NDLON*NDGL)
      INTEGER   ISEC0(2),ISEC1(60),ISEC2(22+(NDGEN-NDGSA+1)),
     &          ISEC3(2),ISEC4(42)
      REAL      ZSEC2(10+2*(NFLEV+1)),ZSEC3(2)
      REAL ZBUF (NDLON*(NDGL+2))
      REAL ZGP (NPROMA,NGP)
      REAL ZFLD (NGPTOTMX)
      CHARACTER CLNOMF*13
      LOGICAL LLICEO(NBDYSZ),LLICEN(NBDYSZ)
#include "fcttim.h"

      INTERFACE
#include "sc2rdg.h"
#include "sc2wrg.h"
      END INTERFACE
      DATA LLFIRST /.TRUE./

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

!*
!     2. OPEN AND SCAN THE FILE, FOR UNCOUPLED RUNS.
!     ----------------------------------------------

!*    2.1 OPEN CLIMATE FILE

      SCANIF:IF(.NOT.LMCC04.AND.LLFIRST) THEN

        MYPROCIF: IF (MYPROC.EQ.1) THEN

! ONLY PROCESSOR 1 SHOULD OPEN 

          CLNOMF='ICMCL'//CNMEXP(1:4)//'INIT'
          WRITE(UNIT=NULOUT,FMT='(A)') ' READ CLIMATE FIELDS FROM GRIB '
          WRITE(UNIT=NULOUT,FMT='(A,A)')
     &     ' INITIAL DATA TO BE READ FROM FILE ',CLNOMF
          CALL PBOPEN(IUNITC,CLNOMF,'r',IRET)
          IF(IRET.NE.0) THEN
            WRITE(NULOUT,'(A,I2)')
     &       'UPDCLIEDM: PROBLEM IN PBOPEN, IRET=',IRET
            CALL ABOR1('UPDCLIEDM: PROBLEM IN PBOPEN')
          ENDIF

!*    2.2 READ, DECODE HEADERS, CHECK THE FIELDS AND POSITIONS THE FILE

          ILENGG=NDLON*NDGL
          ILENBYT=NINTLEN*ILENGG
          IPOI=0
          SCAN: DO JTIM=1,10000
            DO JCL=1,NCLIM
              IRET=0
              CALL PBGRIB(IUNITC,IGRIG,ILENBYT,ILONG,IRET)
              IBYT=ILONG
              IF(IRET.EQ.0) THEN
                ILONG=ILONG/NINTLEN
              ELSEIF(IRET.EQ.-1) THEN
                ITIM=JTIM-1
                EXIT SCAN
              ELSE      
                WRITE(NULOUT,'(A,I2)')
     &           'UPDCLIEDM: PROBLEM IN PBGRIB, IRET=',IRET
                CALL ABOR1('UPDCLIEDM: PROBLEM IN PBGRIB')
              ENDIF   
              CALL GRIBEX(ISEC0,ISEC1,ISEC2,ZSEC2,ISEC3,ZSEC3,ISEC4,
     &         ZBUF,ILENGG,IGRIG,ILONG,IWORD,'I',IERR)
              IPARAM=ISEC1(6)
              IYYMD=ISEC1(12)+ISEC1(11)*100+ISEC1(10)*10000+
     &         (ISEC1(21)-1)*1000000
              WRITE(NULOUT,'(A,I3,A,I8.8,A)')
     &         'UPDCLIEDM: PARAMETER ',IPARAM, ' FOR DATE ',
     &         IYYMD,' FOUND IN CLIMATE FILE'
              ILEVTY=ISEC1(7)
              ILEVEL=0
              IREPRT=ISEC2(1)

!      check some parameters

              IF (IREPRT.NE.4) THEN
                WRITE(NULOUT,'(" UPDCLIEDM :UNEXPECTED DATA ",
     &           "REPRESENTATION TYPE",I6)') IREPRT
                CALL ABOR1
     &           (' UPDCLIEDM:INVALID DATA REPRESENTATION TYPE')
              ENDIF
              IF(ISEC2(10).NE.NDGNH) THEN
                WRITE(NULOUT,'(" UPDCLIEDM: RESOLUTION OF MODEL ",I6,
     &           " ,OF INITIAL DATA ",I6)') NDGNH,ISEC2(10)
                CALL ABOR1(' UPDCLIEDM : INVALID DATA RESOLUTION')
              ENDIF
              IF(ILEVTY.NE.1.AND.ILEVTY.NE.112) THEN
                WRITE(NULOUT,'(" UDPCLIEDM :  UNEXPECTED LEVEL TYPE ",
     &           I6)') ILEVTY
                CALL ABOR1(' UPDCLIEDM : INVALID LEVEL TYPE')
              ENDIF

              IF( NHTYP.NE.0 )THEN
                DO JGL=1,NDGL
                  IF( NLOENG(JGL).NE.ISEC2(22+JGL) )THEN
                    WRITE(NULOUT,*) ' UPDCLIEDM :'
                    WRITE(NULOUT,*) ' INCONSISTENT REDUCED GRID'
                    WRITE(NULOUT,*) ' IN MODEL ',(NLOENG(J),J=1,NDGL)
                    WRITE(NULOUT,*) ' IN FILE  ',(ISEC2(22+J),J=1,NDGL)
                    CALL ABOR1(' UPDCLIEDM : INCONSISTENT REDUCED GRID')
                  ENDIF
                ENDDO
              ENDIF

!      record/communicate field index

              IF( NCLIGC(JCL).EQ.IPARAM )THEN
                IINFO(JTIM,1,JCL)=IPOI
                IINFO(JTIM,2,JCL)=IYYMD
              ELSE
                WRITE(NULOUT,'("UPDCLIEDM: SKIPPING OVER FIELD,",
     &            "GRIB CODE=",I3)') IPARAM
                CALL ABOR1(' UPDCLIEDM : UNEXPECTED FIELD')
              ENDIF
              IPOI=IPOI+IBYT
            ENDDO
          ENDDO SCAN

! Check fields come in a consistent order and position file at the
!   right place

          ITIME=NINT(PTSTEP)
          IF (LTWOTL) THEN
            IZTE=NINT(PTSTEP*(REAL(NSTOP)+0.5))
          ELSE
            IZTE=ITIME*NSTOP
          ENDIF
          ISTADDE=IZTE/NINT(RDAY)
          CALL UPDCAL(IJ0,IM0,IA0,ISTADDE,IJE,IME,IAE,ILMOIS,NULOUT)
          IF (LMCCIEC) THEN
            IF (IJOUR.GT.15) THEN
              ICCYY0=IAN
              IMM0=IMOIS
            ELSE
              IMM0=1+MOD(IMOIS+10,12)
              IF (IMM0.EQ.12) THEN
                ICCYY0=IAN-1
              ELSE
                ICCYY0=IAN
              ENDIF
            ENDIF
            IF (IJE.GT.15) THEN
              IMME=1+MOD(IME,12)
              IF (IMME.EQ.1) THEN
                ICCYYE=IAE+1
              ELSE
                ICCYYE=IAE
              ENDIF
            ELSE
              ICCYYE=IAE
              IMM0=IME
            ENDIF

! Locates the first field needed

            IYYM0=IMM0+100*ICCYY0
            LLFOUND=.FALSE.
            DO J=1,ITIM
              IF (IYYM0.EQ.IINFO(J,2,1)/100) THEN
                IFIRST=J
                IADD=IINFO(J,1,1)
                LLFOUND=.TRUE.
                EXIT
              ENDIF
            ENDDO
            IF (.NOT.LLFOUND) THEN
              CALL ABOR1(' UPDCLIEDM : FIRST FILE NOT FOUND')
            ENDIF

! Check all fields in the right time order

            ICOU=IFIRST
            DO JY=ICCYY0,ICCYYE
              IF (JY.EQ.ICCYY0) THEN
                IIM1=IMM0
              ELSE
                IIM1=1
              ENDIF
              IF (JY.EQ.ICCYYE) THEN
                IIM2=IMME
              ELSE
                IIM2=12
              ENDIF
              DO JM=IIM1,IIM2
                IDUMY=JM+100*JY
                DO JCL=1,NCLIM
                  IF (IDUMY.NE.IINFO(ICOU,2,JCL)/100) THEN
                    WRITE(NULOUT,'(A,I4,A,I6.6,A)')
     &               'UPDCLIEDM: FIELD ',NCLIGC(JCL),' NOT FOUND FOR ',
     &               IDUMY,'00'
                    CALL ABOR1(' UPDCLIEDM : FIELD NOT FOUND')
                  ENDIF
                ENDDO
                ICOU=ICOU+1
              ENDDO
            ENDDO
            IDIF=-999
            IJDCR=-999

          ELSE

! Locates the first field needed

            IJUL0=RJUDAT(IAN,IMOIS,IJOUR)
            DO J=1,ITIM
              IA=NCCAA(IINFO(J,2,1))
              IM=NMM(IINFO(J,2,1))
              ID=NDD(IINFO(J,2,1))
              IJUL=RJUDAT(IA,IM,ID)
              IF (IJUL.GT.IJUL0) THEN
                IF (J.EQ.1) THEN
                  WRITE(NULOUT,'(A,I8.8)')
     &             'UPDCLIEDM: FIRST FILE IS FOR ',IINFO(J,2,1)
                  CALL ABOR1(' UPDCLIEDM : FIRST FILE NEEDED NOT FOUND')
                ENDIF
                IFIRST=J-1
                IADD=IINFO(IFIRST,1,1)
                EXIT
              ENDIF
            ENDDO

! Check all fields in the right time order

            IA=NCCAA(IINFO(IFIRST,2,1))
            IM=NMM(IINFO(IFIRST,2,1))
            ID=NDD(IINFO(IFIRST,2,1))
            IJUL1=RJUDAT(IA,IM,ID)
            IJDCR=IJUL1
            IA=NCCAA(IINFO(IFIRST+1,2,1))
            IM=NMM(IINFO(IFIRST+1,2,1))
            ID=NDD(IINFO(IFIRST+1,2,1))
            IJUL2=RJUDAT(IA,IM,ID)
            IDIF=IJUL2-IJUL1
            IF (NCLIM.GT.1) THEN
              DO JCL=2,NCLIM
                IA=NCCAA(IINFO(IFIRST,2,JCL))
                IM=NMM(IINFO(IFIRST,2,JCL))
                ID=NDD(IINFO(IFIRST,2,JCL))
                IJUL1=RJUDAT(IA,IM,ID)
                IA=NCCAA(IINFO(IFIRST+1,2,JCL))
                IM=NMM(IINFO(IFIRST+1,2,JCL))
                ID=NDD(IINFO(IFIRST+1,2,JCL))
                IJUL2=RJUDAT(IA,IM,ID)
                IDIFD=IJUL2-IJUL1
                IF (IDIFD.NE.IDIF) THEN
                  WRITE(NULOUT,'(A,2I20,A,I4)')
     &             'UPDCLIEDM: JULIAN DAYS ',IJUL1,IJUL2,' FOR FIELD '
     &             ,NCLIGC(JCL)
                  WRITE(NULOUT,'(A,I2)')
     &             'UPDCLIEDM: DIFFERENCE EXPECTED ',IDIF
                  CALL ABOR1(' UPDCLIEDM : IRREGULARLY SPACED FIELDS')
                ENDIF
              ENDDO
            ENDIF
            DO J=IFIRST+1,ITIM-1
              DO JCL=1,NCLIM
                IA=NCCAA(IINFO(J,2,JCL))
                IM=NMM(IINFO(J,2,JCL))
                ID=NDD(IINFO(J,2,JCL))
                IJUL1=RJUDAT(IA,IM,ID)
                IA=NCCAA(IINFO(J+1,2,JCL))
                IM=NMM(IINFO(J+1,2,JCL))
                ID=NDD(IINFO(J+1,2,JCL))
                IJUL2=RJUDAT(IA,IM,ID)
                IDIFD=IJUL2-IJUL1
                IF (IDIFD.NE.IDIF) THEN
                  WRITE(NULOUT,'(A,2I20,A,I4)')
     &             'UPDCLIEDM: JULIAN DAYS ',IJUL1,IJUL2,' FOR FIELD '
     &             ,NCLIGC(JCL)
                  WRITE(NULOUT,'(A,I2)')
     &             'UPDCLIEDM: DIFFERENCE EXPECTED ',IDIF
                  CALL ABOR1(' UPDCLIEDM : IRREGULARLY SPACED FIELDS')
                ENDIF
              ENDDO
            ENDDO
            IJULE=RJUDAT(IAE,IME,IJE)
            DO JCL=1,NCLIM
              IA=NCCAA(IINFO(ITIM,2,JCL))
              IM=NMM(IINFO(ITIM,2,JCL))
              ID=NDD(IINFO(ITIM,2,JCL))
              IJUL2=RJUDAT(IA,IM,ID)
              IDIFD=IJULE-IJUL2
              IF (IDIFD.GT.IDIF) THEN
                WRITE(NULOUT,'(A)')
     &           'UPDCLIEDM: FILE TOO SHORTJULIAN DAYS '
                WRITE(NULOUT,'(A,I20)')
     &           'UPDCLIEDM: FORECAST ENDS ',IJULE
                WRITE(NULOUT,'(A,I20)')
     &           'UPDCLIEDM: CLIMATE DATA ENDS ',IJUL2
                WRITE(NULOUT,'(A,I2)')
     &           'UPDCLIEDM: DIFFERENCE EXPECTED ',IDIF
                CALL ABOR1(' UPDCLIEDM : IRREGULARLY SPACED FIELDS')
              ENDIF
            ENDDO
          ENDIF

! Positions the file in the first field needed

          IRET=0
          CALL PBSEEK(IUNITC,IADD,0,IRET)
          IF(IRET.LT.0) THEN
            WRITE(NULOUT,'(A,I2)')
     &       'UPDCLIEDM: PROBLEM IN PBSEEK, IRET=',IRET
            CALL ABOR1('UPDCLIEDM: PROBLEM IN PBSEEK')
          ENDIF   

! Sends the necessary info

          IDM(1)=IDIF
          IDM(2)=IJDCR
          IDM(3)=IUNITC

        ENDIF MYPROCIF

! Receives the necessary info

        ITAG=19591204
        CALL COMMINT(IDM,3,1,ITAG)
        NDIFC=IDM(1)
        NJDCR=IDM(2)
        NUNITC=IDM(3)

      ENDIF SCANIF

!*
!     3. READ THE FILE, IF NEEDED.
!     -----------------------------

!*****
      IF(.NOT.LMCC04) THEN
!*****

!* Decide if reading time

        IF (LMCCIEC) THEN
          IF (LLFIRST) THEN
            LLREAD=.TRUE.
            IFIRST=2
          ELSE
            IF (IJOUR.EQ.16) THEN
              LLREAD=.TRUE.
              IFIRST=1
            ELSE
              LLREAD=.FALSE.
              IFIRST=1
            ENDIF
          ENDIF
        ELSE
          IF (LLFIRST) THEN
            LLREAD=.TRUE.
            IFIRST=1
          ELSE
            IFIRST=1
            IJUL=RJUDAT(IAN,IMOIS,IJOUR)
            LLREAD=NJDCR.EQ.IJUL
          ENDIF
        ENDIF

!*    3.1 READ, DECODE AND SELECT THE FIELDS

        ILENGG=NDLON*NDGL
        ILENBYT=NINTLEN*ILENGG
        IF (LLREAD) THEN
          FIRST: DO JF=1,IFIRST
            ILEVEL=JF
            IF (LMCCIEC) THEN
              NP1=3-NP1
              NP2=3-NP2
            ELSE
              NJDCR=NJDCR+NDIFC
            ENDIF
            READ: DO JCL=1,NCLIM
              IPARAM=NCLIGC(JCL)
              IF (MYPROC.EQ.1) THEN
                CALL PBGRIB(NUNITC,IGRIG,ILENBYT,ILONG,IRET)
                IF(IRET.EQ.0) THEN
                  ILONG=ILONG/NINTLEN
                ELSE      
                  WRITE(NULOUT,'(A,I2)')
     &             'UPDCLIEDM: PROBLEM IN PBGRIB, IRET=',IRET
                  CALL ABOR1('UPDCLIEDM: PROBLEM IN PBGRIB')
                ENDIF   
                CALL GRIBEX(ISEC0,ISEC1,ISEC2,ZSEC2,ISEC3,ZSEC3,ISEC4,
     &           ZBUF,ILENGG,IGRIG,ILONG,IWORD,'D',IERR)
                IPAR=ISEC1(6)
                IYYMD=ISEC1(12)+ISEC1(11)*100+ISEC1(10)*10000+
     &           (ISEC1(21)-1)*1000000
                WRITE(NULOUT,'(A,I3,A,I8.8,A)')
     &           'UPDCLIEDM: PARAMETER ',IPARAM, ' FOR DATE ',
     &           IYYMD,' READ FROM CLIMATE FILE'

!        distribute field to nodes

                CALL ISNDGPF(ZBUF,ZFLD,IPARAM,ILEVEL)

              ENDIF

! ALL PROCESSORS SHOULD NOW RECEIVE

              CALL IRCVGPF(CLIMR(1,NP2,JCL),ZFLD,IPARAM,ILEVEL,1)

            ENDDO READ
          ENDDO FIRST
        ENDIF

!*    3.2  Read SST and ice mask from Coupler

!      OASIS convention (see sstcli.f) is to set ice mask as follows:
!        2.0  for newly formed ice (during the last day)
!        1.0  for old ice
!        0.0  for no ice


!*****
      ELSE
!*****

        IRCV=1
        ILEVEL=0
        IPARAM1=300+139
        IPARAM2=300+208
        IF( MYPROC.EQ.IRCV )THEN
          OPEN(UNIT=NULCO,FILE='sstatmos',FORM='UNFORMATTED',
     &         POSITION='REWIND')
          READ(NULCO) ZSST, ZICE
          CLOSE(NULCO)
          CALL ISNDGPF(ZSST,ZFLD,IPARAM1,ILEVEL)
          CALL ISNDGPF(ZICE,ZFLD,IPARAM2,ILEVEL)
        ENDIF
        CALL IRCVGPF(CLIMR(1,1,1),ZFLD,IPARAM1,ILEVEL,IRCV)
        CALL IRCVGPF(CLIMR(1,1,2),ZFLD,IPARAM2,ILEVEL,IRCV)

!*****
      ENDIF
!*****

!*
!     4. TIME INTERPOLATION.
!     ----------------------

      IF (LMCCIEC) THEN
        ZPOID1=REAL(IJT2-IJOUR)/REAL(IJT2-IJT1)
        ZPOID2=1.-ZPOID1
      ENDIF

      DO JSTGLO=1,NGPTOT,NPROMA
        IEND=MIN(NPROMA,NGPTOT-JSTGLO+1)
        IST=1
        IPCT=NLATPBF(1)
        CALL SC2RDG(NPROMA,IPCT,NGP,NIOGPP,NDGSA,
     &    GPPBUF,NLENGPPB,NSTAGPPB(IPCT),JSTGLO,LIOGPP,
     &    IST,IEND,NPCKFGP,NEXPBGP,ZGP)
!*****
        IF (.NOT.LMCC04) THEN
!*****
          DO JCL=1,NCLIM
            IPARAM=NCLIGC(JCL)
            IF (IPARAM.EQ.139) THEN

!    DEFINE LOGICALS FOR OLD AND NEW SEA-ICE

              DO JROF =1,IEND
                IF(ZGP(JROF,MVFITM).LE.0.5)THEN
                  IF (LMCCIEC) THEN
                    ZTS=CLIMR(JSTGLO+JROF-1,NP1,JCL)*ZPOID1
     &               +CLIMR(JSTGLO+JROF-1,NP2,JCL)*ZPOID2
                  ELSE
                    ZTS=CLIMR(JSTGLO+JROF-1,NP2,JCL)
                  ENDIF
!    SEA OR SEA-ICE
!                  LLICEO(JROF)=ZGP(JROF,MTRENU0).LE.RTFREEZ
!                  LLICEN(JROF)=ZTS.LE.RTFREEZ
                  IF (ZGP(JROF,MTRENU0).GT.RTFREEZ.OR.
     &                ZTS.GT.RTFREEZ) THEN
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
!                ELSE
!                  LLICEO(JROF)=.FALSE.
!                  LLICEN(JROF)=.FALSE.
                ENDIF
              ENDDO
            ELSEIF (IPARAM.EQ.174) THEN
              DO JROF =1,IEND
                IF (LMCCIEC) THEN
                  ZTS=CLIMR(JSTGLO+JROF-1,NP1,JCL)*ZPOID1
     &             +CLIMR(JSTGLO+JROF-1,NP2,JCL)*ZPOID2
                ELSE
                  ZTS=CLIMR(JSTGLO+JROF-1,NP2,JCL)
                ENDIF
                ZGP(JROF,MVFALBF)    =ZTS
              ENDDO
            ENDIF
          ENDDO

!*****
        ELSE
!*****

!    DEFINE LOGICALS FOR OLD AND NEW SEA-ICE

          DO JROF =1,IEND
            IF(ZGP(JROF,MVFITM).LE.0.5)THEN
!    SEA OR SEA-ICE
              LLICEO(JROF)=ZGP(JROF,MTRENU0).LE.RTFREEZ
              LLICEN(JROF)=CLIMR(JSTGLO+JROF-1,1,2).GT.0.5
            ELSE
              LLICEO(JROF)=.FALSE.
              LLICEN(JROF)=.FALSE.
            ENDIF
          ENDDO
          DO JROF =1,IEND
            IF(ZGP(JROF,MVFITM).LE.0.5)THEN
!    SEA OR SEA-ICE
              ZTS=CLIMR(JSTGLO+JROF-1,1,1)
              IF(LLICEN(JROF)) ZTS=RTFREEZ-0.1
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
!*****
        ENDIF
!*****
        CALL SC2WRG(NPROMA,IPCT,NGP,NIOGPP,NDGSA,
     &    GPPBUF,NLENGPPB,NSTAGPPB(IPCT),JSTGLO,LIOGPP,
     &    IST,IEND,NPCKFGP,NEXPBGP,ZGP)
      ENDDO

      LLFIRST=.FALSE.

      RETURN
      END SUBROUTINE UPDCLIEDM
