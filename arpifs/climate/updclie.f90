      SUBROUTINE UPDCLIE(PTSTEP)

!**** *UPDCLIE*

!     PURPOSE.
!     --------

!     Updates the climatological data 
!     (ECMWF version, distributed or shared memory)

!**   INTERFACE.
!     ----------

!     CALL UPDCLIE(PTSTEP)

!        Explicit arguments :
!        --------------------
!        PTSTEP: TIME STEP

!     METHOD.
!     -------

!     Reads the time-varying climate fields (currently SST and albedo
!     only). Two options are possible: a) time interpolation (in which
!     the input file contains monthly fields) whereby for a given day,
!     the value is interpolated linearly between the 15th of the nearest
!     months; b) No time interpolation, the most recent fields are used.
!     Values for all months are on unit NUNITC. Special care is taken
!     when transition between sea and sea-ice occurs.

!     If the OASIS coupler is active, SST and sea ice data are taken
!     from OASIS, and not read from the climate files.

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
!         T.Stockdale  15.07.98   Merge updcliesm and updcliedm,
!                                 include latest OASIS coupling.

      USE YOEVDF   , ONLY : RTFREEZ
      USE YOMCST   , ONLY : RDAY
      USE YOMCT0   , ONLY : NSTOP    ,CNMEXP   ,LIOGPP   ,LTWOTL   ,
     &            LMESSP
      USE YOMDIM   , ONLY : NDGL     ,NDGSA    ,NDGEN    ,NDGNH    ,
     &            NDLON    ,NFLEV    ,NPROMA   ,NDLSM
      USE YOMDPHY  , ONLY : NGP
      USE YOMGEM   , ONLY : NGPTOT   ,NGPTOTMX ,NBDYSZ   ,NHTYP    ,
     &            NLOENG   ,NLOEN    ,NSTAGP
      USE YOMGPPB  , ONLY : NLENGPPB ,GPPBUF   ,NSTAGPPB
      USE YOMIOS   , ONLY : NIOGPP   ,NPCKFGP  ,NEXPBGP
      USE YOMLUN   , ONLY : NULOUT   ,NULCO    ,NULERR
      USE YOMMCC   , ONLY : NCLIMTOT ,NCLIMR   ,NCLIGC   ,NDIFC    ,
     &            NJDCR    ,NP1      ,NP2      ,NUNITC   ,CLIMR    ,
     &            LMCC04   ,LMCCIEC  ,NOACOMM
      USE YOMCOU   , ONLY : NCULF
      USE YOMMP    , ONLY : MYPROC
      USE YOMMSC   , ONLY : NINTLEN  ,NREALEN
      USE YOMSC2   , ONLY : NLATPBF  ,NSLBCT   ,NSTABUF  ,NCIST    ,
     &            NCIEND   ,NSLBR
      USE YOMRIP   , ONLY : NINDAT   ,NSTADD
      USE PTRGP0   , ONLY : MTSLNU0  ,MTRENU0
      USE PTRGP9   , ONLY : MTSLNU9  ,MTRENU9
      USE PTRGPD   , ONLY : MVFALBF  ,MVFITM

      IMPLICIT LOGICAL(L)

      INTEGER ILMOIS(12),IDM(3)
      INTEGER IINFO(10000,2,NCLIMR)
      INTEGER IGRIG(NDLON*NDGL)
      INTEGER   ISEC0(2),ISEC1(60),ISEC2(22+(NDGEN-NDGSA+1)),
     &          ISEC3(2),ISEC4(42)
      REAL      ZSEC2(10+2*(NFLEV+1)),ZSEC3(2)
      REAL ZBUF (NDLON*(NDGL+2))
      REAL ZSST (NDLON*NDGL), ZICE (NDLON*NDGL)
      REAL ZGP (NPROMA,NGP)
      REAL ZFLD (NGPTOTMX)  , ZFLDB (NGPTOTMX)
      REAL ZFIELD (0:NDLSM,NDGSA:NDGEN,NCLIMTOT)
      CHARACTER CLNOMF*13
      CHARACTER CLFIELD*8
      LOGICAL LLICEO(0:NBDYSZ),LLICEN(0:NBDYSZ)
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

      IF(LIOGPP) THEN
        CALL ABOR1('UPDCLIE: LIOGPP NOT CODED')
      ENDIF


!*
!     2. OPEN AND SCAN THE FILE, IF CLIMATE FIELDS REQUIRED
!     -----------------------------------------------------

!*    2.1 OPEN CLIMATE FILE

      SCANIF:IF(NCLIMR.GE.1.AND.LLFIRST) THEN

        MYPROCIF: IF (MYPROC.EQ.1) THEN

! ONLY PROCESSOR 1 SHOULD OPEN 

          CLNOMF='ICMCL'//CNMEXP(1:4)//'INIT'
          WRITE(UNIT=NULOUT,FMT='(A)') ' READ CLIMATE FIELDS FROM GRIB '
          WRITE(UNIT=NULOUT,FMT='(A,A)')
     &     ' INITIAL DATA TO BE READ FROM FILE ',CLNOMF
          CALL PBOPEN(IUNITC,CLNOMF,'r',IRET)
          IF(IRET.NE.0) THEN
            WRITE(NULERR,'(A,I2)')
     &       'UPDCLIE: PROBLEM IN PBOPEN, IRET=',IRET
            CALL ABOR1('UPDCLIE: PROBLEM IN PBOPEN')
          ENDIF

!*    2.2 READ, DECODE HEADERS, CHECK THE FIELDS AND POSITIONS THE FILE

          ILENGG=NDLON*NDGL
          ILENBYT=NINTLEN*ILENGG
          IPOI=0
          SCAN: DO JTIM=1,10000
            DO JCL=1,NCLIMR
              IRET=0
              CALL PBGRIB(IUNITC,IGRIG,ILENBYT,ILONG,IRET)
              IBYT=ILONG
              IF(IRET.EQ.0) THEN
                ILONG=ILONG/NINTLEN
              ELSEIF(IRET.EQ.-1) THEN
                ITIM=JTIM-1
                EXIT SCAN
              ELSE      
                WRITE(NULERR,'(A,I2)')
     &           'UPDCLIE: PROBLEM IN PBGRIB, IRET=',IRET
                CALL ABOR1('UPDCLIE: PROBLEM IN PBGRIB')
              ENDIF   
              CALL GRIBEX(ISEC0,ISEC1,ISEC2,ZSEC2,ISEC3,ZSEC3,ISEC4,
     &         ZBUF,ILENGG,IGRIG,ILONG,IWORD,'I',IERR)
              IPARAM=ISEC1(6)
              IYYMD=ISEC1(12)+ISEC1(11)*100+ISEC1(10)*10000+
     &         (ISEC1(21)-1)*1000000
              WRITE(NULOUT,'(A,I3,A,I8.8,A)')
     &         'UPDCLIE: PARAMETER ',IPARAM, ' FOR DATE ',
     &         IYYMD,' FOUND IN CLIMATE FILE'
              ILEVTY=ISEC1(7)
              ILEVEL=0
              IREPRT=ISEC2(1)

!      check some parameters

              IF (IREPRT.NE.4) THEN
                WRITE(NULERR,'(" UPDCLIE :UNEXPECTED DATA ",
     &           "REPRESENTATION TYPE",I6)') IREPRT
                CALL ABOR1
     &           (' UPDCLIE:INVALID DATA REPRESENTATION TYPE')
              ENDIF
              IF(ISEC2(10).NE.NDGNH) THEN
                WRITE(NULERR,'(" UPDCLIE: RESOLUTION OF MODEL ",I6,
     &           " ,OF INITIAL DATA ",I6)') NDGNH,ISEC2(10)
                CALL ABOR1(' UPDCLIE : INVALID DATA RESOLUTION')
              ENDIF
              IF(ILEVTY.NE.1.AND.ILEVTY.NE.112) THEN
                WRITE(NULERR,'(" UDPCLIEDM :  UNEXPECTED LEVEL TYPE ",
     &           I6)') ILEVTY
                CALL ABOR1(' UPDCLIE : INVALID LEVEL TYPE')
              ENDIF

              IF( NHTYP.NE.0 )THEN
                DO JGL=1,NDGL
                  IF( NLOENG(JGL).NE.ISEC2(22+JGL) )THEN
                    WRITE(NULERR,*) ' UPDCLIE :'
                    WRITE(NULERR,*) ' INCONSISTENT REDUCED GRID'
                    WRITE(NULERR,*) ' IN MODEL ',(NLOENG(J),J=1,NDGL)
                    WRITE(NULERR,*) ' IN FILE  ',(ISEC2(22+J),J=1,NDGL)
                    CALL ABOR1(' UPDCLIE : INCONSISTENT REDUCED GRID')
                  ENDIF
                ENDDO
              ENDIF

!      record/communicate field index

              IF( NCLIGC(JCL).EQ.IPARAM )THEN
                IINFO(JTIM,1,JCL)=IPOI
                IINFO(JTIM,2,JCL)=IYYMD
              ELSE
                WRITE(NULERR,'("UPDCLIE: SKIPPING OVER FIELD,",
     &            "GRIB CODE=",I3)') IPARAM
                CALL ABOR1(' UPDCLIE : UNEXPECTED FIELD')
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
              IMME=IME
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
              CALL ABOR1(' UPDCLIE : FIRST FILE NOT FOUND')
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
                DO JCL=1,NCLIMR
                  IF (IDUMY.NE.IINFO(ICOU,2,JCL)/100) THEN
                    WRITE(NULERR,'(A,I4,A,I6.6,A)')
     &               'UPDCLIE: FIELD ',NCLIGC(JCL),' NOT FOUND FOR ',
     &               IDUMY,'00'
                    CALL ABOR1(' UPDCLIE : FIELD NOT FOUND')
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
                  WRITE(NULERR,'(A,I8.8)')
     &             'UPDCLIE: FIRST FILE IS FOR ',IINFO(J,2,1)
                  CALL ABOR1(' UPDCLIE : FIRST FILE NEEDED NOT FOUND')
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
            IF (NCLIMR.GT.1) THEN
              DO JCL=2,NCLIMR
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
                  WRITE(NULERR,'(A,2I20,A,I4)')
     &             'UPDCLIE: JULIAN DAYS ',IJUL1,IJUL2,' FOR FIELD '
     &             ,NCLIGC(JCL)
                  WRITE(NULERR,'(A,I2)')
     &             'UPDCLIE: DIFFERENCE EXPECTED ',IDIF
                  CALL ABOR1(' UPDCLIE : IRREGULARLY SPACED FIELDS')
                ENDIF
              ENDDO
            ENDIF
            DO J=IFIRST+1,ITIM-1
              DO JCL=1,NCLIMR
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
                  WRITE(NULERR,'(A,2I20,A,I4)')
     &             'UPDCLIE: JULIAN DAYS ',IJUL1,IJUL2,' FOR FIELD '
     &             ,NCLIGC(JCL)
                  WRITE(NULERR,'(A,I2)')
     &             'UPDCLIE: DIFFERENCE EXPECTED ',IDIF
                  CALL ABOR1(' UPDCLIE : IRREGULARLY SPACED FIELDS')
                ENDIF
              ENDDO
            ENDDO
            IJULE=RJUDAT(IAE,IME,IJE)
            DO JCL=1,NCLIMR
              IA=NCCAA(IINFO(ITIM,2,JCL))
              IM=NMM(IINFO(ITIM,2,JCL))
              ID=NDD(IINFO(ITIM,2,JCL))
              IJUL2=RJUDAT(IA,IM,ID)
              IDIFD=IJULE-IJUL2
              IF (IDIFD.GT.IDIF) THEN
                WRITE(NULERR,'(A)')
     &           'UPDCLIE: FILE TOO SHORTJULIAN DAYS '
                WRITE(NULERR,'(A,I20)')
     &           'UPDCLIE: FORECAST ENDS ',IJULE
                WRITE(NULERR,'(A,I20)')
     &           'UPDCLIE: CLIMATE DATA ENDS ',IJUL2
                WRITE(NULERR,'(A,I2)')
     &           'UPDCLIE: DIFFERENCE EXPECTED ',IDIF
                CALL ABOR1(' UPDCLIE : IRREGULARLY SPACED FIELDS')
              ENDIF
            ENDDO
          ENDIF

! Positions the file in the first field needed

          IRET=0
          CALL PBSEEK(IUNITC,IADD,0,IRET)
          IF(IRET.LT.0) THEN
            WRITE(NULERR,'(A,I2)')
     &       'UPDCLIE: PROBLEM IN PBSEEK, IRET=',IRET
            CALL ABOR1('UPDCLIE: PROBLEM IN PBSEEK')
          ENDIF   

! Sends the necessary info

          IDM(1)=IDIF
          IDM(2)=IJDCR
          IDM(3)=IUNITC

        ENDIF MYPROCIF

! Receives the necessary info

        IF(LMESSP) THEN
          ITAG=19591204
          CALL COMMINT(IDM,3,1,ITAG)
        ENDIF

        NDIFC=IDM(1)
        NJDCR=IDM(2)
        NUNITC=IDM(3)

      ENDIF SCANIF

!
!*    3. READ THE FILE, IF NEEDED.
!     -----------------------------

      READIF: IF(NCLIMR.GE.1) THEN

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
            READ: DO JCL=1,NCLIMR
              IPARAM=NCLIGC(JCL)
              IF (MYPROC.EQ.1) THEN
                CALL PBGRIB(NUNITC,IGRIG,ILENBYT,ILONG,IRET)
                IF(IRET.EQ.0) THEN
                  ILONG=ILONG/NINTLEN
                ELSE      
                  WRITE(NULERR,'(A,I2)')
     &             'UPDCLIE: PROBLEM IN PBGRIB, IRET=',IRET
                  CALL ABOR1('UPDCLIE: PROBLEM IN PBGRIB')
                ENDIF   
                CALL GRIBEX(ISEC0,ISEC1,ISEC2,ZSEC2,ISEC3,ZSEC3,ISEC4,
     &           ZBUF,ILENGG,IGRIG,ILONG,IWORD,'D',IERR)
                IPAR=ISEC1(6)
                IYYMD=ISEC1(12)+ISEC1(11)*100+ISEC1(10)*10000+
     &           (ISEC1(21)-1)*1000000
                WRITE(NULOUT,'(A,I3,A,I8.8,A)')
     &           'UPDCLIE: PARAMETER ',IPARAM, ' FOR DATE ',
     &           IYYMD,' READ FROM CLIMATE FILE'

!        distribute field to nodes

                IF(LMESSP) THEN
                  CALL ISNDGPF(ZBUF,ZFLD,IPARAM,ILEVEL)
                ENDIF

              ENDIF

! ALL PROCESSORS SHOULD NOW RECEIVE

              IF(LMESSP) THEN
                CALL IRCVGPF(CLIMR(1,NP2,JCL),ZFLD,IPARAM,ILEVEL,1)
              ELSE
                DO J=1,NGPTOT
                  CLIMR(J,NP2,JCL)=ZBUF(J)
                ENDDO
              ENDIF

            ENDDO READ
          ENDDO FIRST
        ENDIF

      ENDIF READIF


!*    3.2  Read SST and ice mask from OASIS coupler, if needed

!      OASIS convention (see sstcli.f) is to set ice mask as follows:
!        2.0  for newly formed ice (during the last day)
!        1.0  for old ice
!        0.0  for no ice

      OASISGET: IF(LMCC04) THEN

        IRCV=1
        ILEVEL=0
        IPARAM1=139
!  Use 208 for sea ice (local to this subroutine)
        IPARAM2=208
        IF(MYPROC.EQ.IRCV)THEN
          IF(NOACOMM.EQ.2) THEN
            OPEN(UNIT=NULCO,FILE='sstatmos',FORM='UNFORMATTED',
     &           POSITION='REWIND')
            READ(NULCO) CLFIELD
            IF(CLFIELD.NE.'SSTATMOS')
     &          CALL ABOR1('UPDCLIE: wrong field in sstatmos')
            READ(NULCO) ZSST
            READ(NULCO) CLFIELD
            IF(CLFIELD.NE.'ICEATMOS')
     &          CALL ABOR1('UPDCLIE: wrong field in sstatmos')
            READ(NULCO) ZICE
            CLOSE(NULCO)
          ELSEIF(NOACOMM.EQ.3) THEN
            CALL SVIPC_READ(NCULF(1),ZSST,NDGL*NDLON*NREALEN,IRET)
            CALL SVIPC_READ(NCULF(2),ZICE,NDGL*NDLON*NREALEN,IRET)
            IF(IRET.LE.0) THEN
               WRITE(NULERR,*) 'SVIPC retcode is ',IRET
               CALL ABOR1('UPDCLIE: fatal error in SVIPC_READ')
            ELSE
               WRITE(NULOUT,*) 'SVIPC number of bytes read is ',IRET
            ENDIF
          ELSE
            WRITE(NULERR,
     &          '("UPDCLIE: Not coded for NOACOMM=",I2)') NOACOMM
            CALL ABOR1('UPDCLIE: No code written')
          ENDIF
          IF(LMESSP) THEN
!           * ZFLDB needed for case NPROC=1, to prevent overwrite of ZFLDB
            CALL ISNDGPF(ZSST,ZFLD ,IPARAM1,ILEVEL)
            CALL ISNDGPF(ZICE,ZFLDB,IPARAM2,ILEVEL)
          ENDIF
          WRITE(NULOUT,'("UPDCLIE: data read from OASIS")')
        ENDIF

        IF(LMESSP) THEN
          CALL IRCVGPF(CLIMR(1,NP2,NCLIMR+1),ZFLD ,IPARAM1,ILEVEL,IRCV)
          CALL IRCVGPF(CLIMR(1,NP2,NCLIMR+2),ZFLDB,IPARAM2,ILEVEL,IRCV)
        ELSE
          DO J=1,NGPTOT
            CLIMR(J,NP2,NCLIMR+1)=ZSST(J)
            CLIMR(J,NP2,NCLIMR+2)=ZICE(J)
          ENDDO
        ENDIF

        NCLIGC(NCLIMR+1)=IPARAM1
        NCLIGC(NCLIMR+2)=IPARAM2

      ENDIF OASISGET

!*
!     4. TIME INTERPOLATION AND WRITING OF CLIMATE FIELDS
!     ---------------------------------------------------

      IF (LMCCIEC) THEN
        ZPOID1=REAL(IJT2-IJOUR)/REAL(IJT2-IJT1)
        ZPOID2=1.-ZPOID1
      ENDIF

!*****
      IF(LMESSP) THEN
!*****

        DO JSTGLO=1,NGPTOT,NPROMA
          IEND=MIN(NPROMA,NGPTOT-JSTGLO+1)
          IST=1
          IPCT=NLATPBF(1)
          CALL SC2RDG(NPROMA,IPCT,NGP,NIOGPP,NDGSA,
     &      GPPBUF,NLENGPPB,NSTAGPPB(IPCT),JSTGLO,LIOGPP,
     &      IST,IEND,NPCKFGP,NEXPBGP,ZGP)

          IF(LMCC04) THEN
            ICLIM=NCLIMR+1
          ELSE
            ICLIM=NCLIMR
          ENDIF

          FIELDP: DO JCL=1,ICLIM
            IPARAM=NCLIGC(JCL)

            IF (IPARAM.EQ.139) THEN
              DO JROF =1,IEND
                IF(ZGP(JROF,MVFITM).LE.0.5)THEN
!  No monthly interpolation of SST from OASIS
                  IF (LMCCIEC.AND..NOT.LMCC04) THEN
                    ZTS=CLIMR(JSTGLO+JROF-1,NP1,JCL)*ZPOID1
     &               +CLIMR(JSTGLO+JROF-1,NP2,JCL)*ZPOID2
                  ELSE
                    ZTS=CLIMR(JSTGLO+JROF-1,NP2,JCL)
                  ENDIF
!    DEFINE LOGICALS FOR OLD AND NEW SEA-ICE
                  LLICEO(JROF)=ZGP(JROF,MTRENU0).LE.RTFREEZ
                  IF(LMCC04) THEN
                    LLICEN(JROF)=CLIMR(JSTGLO+JROF-1,NP2,JCL+1).GT.0.5
                    IF(LLICEN(JROF)) ZTS=RTFREEZ-0.1
                  ELSE
                    LLICEN(JROF)=ZTS.LE.RTFREEZ
                  ENDIF
                  IF(.NOT.(LLICEN(JROF).AND.LLICEO(JROF))) THEN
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

          ENDDO FIELDP

          CALL SC2WRG(NPROMA,IPCT,NGP,NIOGPP,NDGSA,
     &      GPPBUF,NLENGPPB,NSTAGPPB(IPCT),JSTGLO,LIOGPP,
     &      IST,IEND,NPCKFGP,NEXPBGP,ZGP)
        ENDDO

!*****
      ELSE
!*****

!       * Create ZFIELD array (over-dimensioned copy of CLIMR), to
!         allow efficient writing of values into ZGP.

        DO JCL=1,NCLIMTOT
          IIND=0
          DO JGL=1,NDGL
            DO JLON=1,NLOEN(JGL)
              IIND=IIND+1
              IF (LMCCIEC.AND..NOT.(LMCC04.AND.JCL.GT.NCLIMR)) THEN
                ZFIELD(JLON,JGL,JCL)=CLIMR(IIND,NP1,JCL)
     &               *ZPOID1+CLIMR(IIND,NP2,JCL)*ZPOID2
              ELSE
                ZFIELD(JLON,JGL,JCL)=CLIMR(IIND,NP2,JCL)
              ENDIF
            ENDDO
            ZFIELD(0,JGL,JCL)=ZFIELD(NLOEN(JGL),JGL,JCL)
            ZFIELD(NLOEN(JGL)+1,JGL,JCL)=ZFIELD(1,JGL,JCL)
            ZFIELD(NLOEN(JGL)+2,JGL,JCL)=ZFIELD(2,JGL,JCL)
          ENDDO
        ENDDO

        DO JJPCT=NDGSA,NSLBR
          IF(NSLBCT(3,JJPCT).EQ.1) THEN
            IPCT=JJPCT
            IGPTSK=1
            IGL1=NSLBCT(1,IPCT)
            IGL2=NSLBCT(2,IPCT)
            IGLST=MAX(1,IGL1)
            IGLEN=MIN(NDGL,IGL2)
            IST  = NCIST(IGLST)
            IEND = NCIEND(IGLEN)
            CALL SC2RDG(NPROMA,IPCT,NGP,NIOGPP,NDGSA,
     &        GPPBUF,NLENGPPB,NSTAGPPB(IPCT),1,LIOGPP,
     &        IST,IEND,NPCKFGP,NEXPBGP,ZGP)
!  The start and end values of ZGP are not defined by the call to SC2RDG
!  To avoid possible problems in the loop, we set values to 99.9
            ZGP(IST-1,MVFITM)=99.9
            ZGP(IEND+1,MVFITM)=99.9
            ZGP(IEND+2,MVFITM)=99.9
            ZGP(IST-1,MTRENU0)=99.9
            ZGP(IEND+1,MTRENU0)=99.9
            ZGP(IEND+2,MTRENU0)=99.9
            ZGP(IST-1,MVFALBF)=99.9
            ZGP(IEND+1,MVFALBF)=99.9
            ZGP(IEND+2,MVFALBF)=99.9

            IF(LMCC04) THEN
              ICLIM=NCLIMR+1
            ELSE
              ICLIM=NCLIMR
            ENDIF

            FIELDS: DO JCL=1,ICLIM
              IPARAM=NCLIGC(JCL)

              IF (IPARAM.EQ.139) THEN
                IROF1=NSTABUF(IGLST)-1
                DO JGL =IGLST,IGLEN
                  DO JLON=0,NLOEN(JGL)+2
                    IROF1=IROF1+1
                    IF(ZGP(IROF1,MVFITM).LE.0.5)THEN
                      ZTS=ZFIELD(JLON,JGL,JCL)
                      IF(LMCC04) THEN
                        LLICEN(JLON)=ZFIELD(JLON,JGL,JCL+1).GT.0.5
                        IF(LLICEN(JLON)) ZTS=RTFREEZ-0.1
                      ELSE
                        LLICEN(JLON)=ZTS.LE.RTFREEZ
                      ENDIF
                      LLICEO(JLON)=ZGP(IROF1,MTRENU0).LE.RTFREEZ
!   UPDATE SURFACE T UNLESS SEA-ICE AT BOTH OLD AND NEW TIMESTEPS
                      IF (.NOT.(LLICEN(JLON).AND.LLICEO(JLON))) THEN
                        ZGP(IROF1,MTRENU0)    =ZTS
                        ZGP(IROF1,MTSLNU0-1+1)=ZGP(IROF1,MTRENU0)
                        ZGP(IROF1,MTSLNU0-1+2)=ZGP(IROF1,MTRENU0)
                        ZGP(IROF1,MTSLNU0-1+3)=ZGP(IROF1,MTRENU0)
                        ZGP(IROF1,MTSLNU0-1+4)=ZGP(IROF1,MTRENU0)

                        ZGP(IROF1,MTRENU9)    =ZGP(IROF1,MTRENU0)
                        ZGP(IROF1,MTSLNU9-1+1)=ZGP(IROF1,MTRENU0)
                        ZGP(IROF1,MTSLNU9-1+2)=ZGP(IROF1,MTRENU0)
                        ZGP(IROF1,MTSLNU9-1+3)=ZGP(IROF1,MTRENU0)
                        ZGP(IROF1,MTSLNU9-1+4)=ZGP(IROF1,MTRENU0)
                      ENDIF
                    ENDIF
                  ENDDO
                ENDDO

              ELSEIF (IPARAM.EQ.174) THEN
                IROF1=NSTABUF(IGLST)-1
                DO JGL =IGLST,IGLEN
                  DO JLON=0,NLOEN(JGL)+2
                    IROF1=IROF1+1
                    ZGP(IROF1,MVFALBF) = ZFIELD(JLON,JGL,JCL)
                  ENDDO
                ENDDO
              ENDIF

            ENDDO FIELDS

            CALL SC2WRG(NPROMA,IPCT,NGP,NIOGPP,NDGSA,
     &        GPPBUF,NLENGPPB,NSTAGPPB(IPCT),1,LIOGPP,
     &        IST,IEND,NPCKFGP,NEXPBGP,ZGP)
          ENDIF
        ENDDO

!*****
      ENDIF
!*****

      LLFIRST=.FALSE.

      WRITE(NULOUT,*) 'UPDCLIE finished'

      RETURN
      END SUBROUTINE UPDCLIE
