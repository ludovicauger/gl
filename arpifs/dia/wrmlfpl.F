      SUBROUTINE WRMLFPL(CDCONF)

!**** *WRMLFPL*  - writes out the model level and sfc fields in GRIB
!                  lagged mode
!     Purpose.
!     --------
!     Write out the model level and sfc fields in GRIB

!**   Interface.
!     ----------
!        *CALL* *WRMLFP(CDCONF)

!        Explicit arguments :     CDCONF - configuration of call
!        --------------------


!        Implicit arguments :      The state variables of the model
!        --------------------

!     Method.
!     -------
!        See documentation
!        - spectral part would only work if input-resol = output resol
!          for vertical and horizontal resolution
!        - surface fields pp. without any fluxes ...

!     Externals.   MODMSEC - modify GRIB headers, output resolution
!     ----------


!     Reference.
!     ----------
!        ECMWF Research Department documentation of the IFS

!     Author.
!     -------
!        Nils Wedi *ECMWF*

!     Modifications.
!     --------------
!       Original : 97-02-20 adapted from WRMLPPG,WRHFPG
!       R. El Khatib 98-10-05 calling sequence to extfpf
!     ------------------------------------------------------------------

      USE YOMMSC   , ONLY : NINTLEN
      USE YOMMP    , ONLY : LSPLITOUT,MYPROC   ,NSTROUT  ,NFLDOUT
      USE YOMLUN   , ONLY : NULOUT   ,NULERR
      USE YOMCT0   , ONLY : CTYPE    ,LFPART2  ,NCONF    ,NPROC    ,
     &            LFDBOP   ,LOBSC1   ,LMESSP
      USE YOMCT3   , ONLY : NSTEP
      USE YOMDIM   , ONLY : NSPEC2   ,NFPAUXB  ,NFPPHYB  ,NFPDYNB
      USE YOMDYN   , ONLY : TSTEP
      USE YOMPHY   , ONLY : LMPHYS
      USE YOEPHY   , ONLY : LEPHYS
      USE YOMOP    , ONLY : CFNGG    ,LINC     ,NFDBREF
      USE YOMRIP   , ONLY : NINDAT   ,NSSSSS
      USE YOMVAR   , ONLY : LTWBGV   ,LTWCGL
      USE YOMGRB   , ONLY : MSEC0    ,MSEC1    ,MSEC3    ,MSEC4    ,
     &            SSEC3    ,MSEC2GG  ,SSEC2    ,NLOCGRB  ,NTOTENS  ,
     &            NENSFNB  ,NJDIAG   ,NJITER   ,NGRBBV   ,NGRBZ    ,
     &            NGRBTCW  ,NGRBTCWV ,NGRBSWL1 ,NGRBSD   ,NGRBLSP  ,
     &            NGRBCP   ,NGRBSF   ,NGRBMSL  ,NGRBSDOR ,NGRBTCC  ,
     &            NGRB10U  ,NGRB10V  ,NGRB2T   ,NGRB2D   ,NGRBSWL2 ,
     &            NGRBSR   ,NGRBE    ,NGRBSWL3 ,NGRBCCC  ,NGRBLCC  ,
     &            NGRBMCC  ,NGRBHCC  ,NGRBSRC  ,NGRBRO   ,NGRBTCO3 ,
     &            NGRBIEWS ,NGRBINSS ,NGRBISHF ,NGRBIE   ,NGRBSWL4 ,
     &            NGRBCSF  ,NGRBLSF  ,NGRBFAL  ,NGRBFSR  ,NGRBFLSR ,
     &            NGRB149  ,NGRB150  ,NGRB153  ,NGRB154  ,NGRB159  ,
     &            NGRB189  ,NGRB194  ,NGRB241  ,NGRB242  ,NGRB249
      USE YOMCST   , ONLY : RDAY     ,RG
      USE YOMAFN   , ONLY : MNAMPDS
      USE YOMFPC   , ONLY : CFPFMT   ,MFPPHY   ,NFPPHY   ,LFPSPEC
      USE YOMFPD   , ONLY : NLAT     ,NLON     ,NFPD1
      USE YOMFPG   , ONLY : NFPMAX   ,NFPRGPL
      USE YOMFPIOS , ONLY : NIOFPP   ,NBLIOFPP ,NIOBFFPP ,NPCKFFPP ,
     &            NEXPBFPP ,NFPXFLD  ,LIOFPP
      USE YOMPFPB  , ONLY : NLENPFPBL,GPFPBUF  ,NSTAPFPB
      USE YOMFP4   , ONLY : NPHYFPB
      USE YOMFP4L  , ONLY : NDYNFPL  ,NAUXFPL  ,NGT0FPL  ,NGT03FPL
      USE PTRFP4   , ONLY : NFLDFPP
      USE YOMFPSC2 , ONLY : NFPROMAL

      IMPLICIT LOGICAL(L)
      PARAMETER(JPMAXFL=10)

! full-pos namelists


      CHARACTER*1 CDCONF
      CHARACTER CLFNSH*210,CLFNRF*30,CLFANA*30,CLHER*30,CLR1*5,CLR2*4
      CHARACTER CLR3*5
      CHARACTER CLFBGV*30
      CHARACTER CLFCGL*30
      CHARACTER CLFNGG*30, CLFPFN2*30
      CHARACTER CLASS*16,CLFLNAM*30
      CHARACTER CLFGRA*30
      CHARACTER CLFINC*30
      CHARACTER CLFDEP*20
      CHARACTER CLINC*4
      CHARACTER CLBL0*8,CLDATA*1,CLSTEP*6,CLPAR*3,CLEVEL*4
      CHARACTER CLDATE*8,CLTIME*2,CLENSFNB*3
      CHARACTER CLSENSJ*1,CLSENSI*2
      CHARACTER*1 CLMODE,CLP
      CHARACTER*7 CLSHXTRA
      CHARACTER*4 CLGGXTRA
      CHARACTER*7 CLGGUXTRA
      REAL ZREAL(NLON(1)*(NLAT(1)+2))
      REAL ZBUF (NLON(1)*(NLAT(1)+2))
      INTEGER IGRIG(NLAT(1)*NLON(1))
      INTEGER ILMO(12)
      INTEGER IBLO1(18),IDDR(30)

      INTEGER,ALLOCATABLE  :: IFLDGB(:),IFLDPT(:)
      INTEGER,ALLOCATABLE  :: IGRIBIOSH(:,:)
      INTEGER,ALLOCATABLE  :: IGRIBIOGG(:,:)

#include "fcttim.h"

      INTERFACE
#include "extgpf.h"
      END INTERFACE            

!     ------------------------------------------------------------------


!*       1.    PREPARATIONS.
!              --------------

      IF( LFPSPEC.OR.LFPART2 ) LSPLITOUT=.FALSE.

      IF( LSPLITOUT )THEN
        ISTROUT = NSTROUT
        ISTROUT = MIN(NSTROUT,NPROC)
        IF( ISTROUT.EQ.0 )THEN
          ISTROUT = NPROC
        ENDIF
      ELSE
        ISTROUT=1
      ENDIF
      CLMODE = 'a'

      ISEC  = NSTEP*TSTEP
      IHOUR = ISEC/3600
      IMIN  = (ISEC-IHOUR*3600)/60
      IDAY  = IHOUR/24

      ILVMX=0
      IF (CDCONF.EQ.'E') THEN
        CLP='P'
        ILVMX=100000
      ELSEIF (CDCONF.EQ.'U') THEN
        CLP='H'
        ILVMX=100000
      ELSEIF (CDCONF.EQ.'Y') THEN
        CLP='V'
        ILVMX=1000
      ELSEIF (CDCONF.EQ.'M') THEN
        CLP='T'
        ILVMX=1000
      ELSEIF (CDCONF.EQ.'Z') THEN
        CLP='S'
        ILVMX=1000
      ENDIF

      ISPECG=(NFPMAX(1)+1)*(NFPMAX(1)+2)/2
      ISPEC2G = ISPECG*2
      ISPEC2  = NSPEC2

      ILENF =ISPECG*2
      ILENG = NLON(1)*NLAT(1)       

!     *  COMPUTE FIELD POINTERS

      LLDYN=CDCONF.EQ.'E'.OR.CDCONF.EQ.'U'.OR.CDCONF.EQ.'Y'.OR.
     &      CDCONF.EQ.'M'.OR.CDCONF.EQ.'Z'
      LLPHY=CDCONF.EQ.'I'
   
      IMAXFLD=0
      IF( CFPFMT.EQ.'GAUSS' ) THEN 
        IMAXFLD=NDYNFPL
      ENDIF
      IF( CFPFMT.EQ.'MODEL' ) THEN 
        IMAXFLD=NAUXFPL
      ENDIF

      ISPA2L=NGT0FPL-NGT03FPL

      IF( CFPFMT.EQ.'GAUSS' ) THEN
        IMAXDYFLD = NFPDYNB
      ELSE
        IMAXDYFLD = NFPAUXB
      ENDIF

      IF (LLPHY.AND.(NFPPHY).GT.0) THEN
        ALLOCATE(IFLDGB(NFPPHYB))
        ALLOCATE(IFLDPT(NFPPHYB))
        ALLOCATE(IGRIBIOGG(3,NFPPHYB))
      ENDIF

!*       1.1   PREPARE FDB

      IF(LFDBOP) THEN
        IF(NTOTENS.GT.0) THEN
          ISTAT = ISETVALFDB(NFDBREF,'stream','enfo')
          WRITE(CLENSFNB,'(I3.3)') NENSFNB
          ISTAT = ISETVALFDB(NFDBREF,'ensemble',CLENSFNB)
        ENDIF   
        IF(NLOCGRB.EQ.7) THEN
          ISTAT = ISETVALFDB(NFDBREF,'stream','sens')
          WRITE(CLSENSJ,'(I1.1)') NJDIAG
          WRITE(CLSENSI,'(I2.2)') NJITER
          ISTAT = ISETVALFDB(NFDBREF,'diagnostic',CLSENSJ)
          ISTAT = ISETVALFDB(NFDBREF,'iteration',CLSENSI)
        ENDIF   
        IF(CTYPE.EQ.'fg') THEN
          IDD    = NDD(NINDAT)
          IMM    = NMM(NINDAT)
          IYYYY  = NCCAA(NINDAT)
          IHOUR1 = MOD(IHOUR+NCTH(NSSSSS),24)
          IF(IHOUR+NCTH(NSSSSS).GE.24) THEN
            CALL UPDCAL(IDD,IMM,IYYYY,1,ID1,IM1,IYYYY1,ILMO,NULOUT)
          ELSE
            ID1    = IDD
            IM1    = IMM
            IYYYY1 = IYYYY
          ENDIF
          IYYMMD = ID1+100*IM1+10000*IYYYY1
          WRITE(CLDATE,'(I8.8)') IYYMMD
          ISTAT = ISETVALFDB(NFDBREF,'date',CLDATE)
          WRITE(CLTIME,'(I2.2)') IHOUR1
          ISTAT = ISETVALFDB(NFDBREF,'time',CLTIME)
        ENDIF   
        WRITE(CLSTEP,'(I6.6)') IHOUR
        ISTAT = ISETVALFDB(NFDBREF,'step',CLSTEP)
      ENDIF

!      -----------------------------------------------------------

!*       4.0   WRITE OUT SURFACE GRID POINT FIELDS
!              -----------------------------------


      IF ( LLPHY.AND..NOT.(LTWBGV.OR.LTWCGL).AND.
     &    (LMPHYS.OR.LEPHYS).OR.LOBSC1.OR.
     &      NCONF.EQ.151.OR.NCONF.EQ.131.OR.NCONF.EQ.101 ) THEN

        IF(LFDBOP) THEN
          ISTAT = ISETVALFDB(NFDBREF,'repr','gg')
          ISTAT = ISETVALFDB(NFDBREF,'levt','s')
        ENDIF


!*       4.1   COPY FROM NPROMA FORMAT TO FIELD FORMAT


        IPT     = 0
        IGGMAX=0
        IMAXFLD=NPHYFPB
! extra case needed for fluxes here , assumed IMAXFLD=NPHYFPB
        DO JFLD=1,IMAXFLD

          IFLD=NFLDFPP(JFLD)
          
          LLPAR=NPHYFPB.GT.0.AND.JFLD.GT.0.AND.JFLD.LE.NPHYFPB

          IF( LLPAR ) THEN
            ICODE = MNAMPDS(IFLD)
            IPOS  = ISRCHEQ(NFPPHY,MFPPHY,1,ICODE)
            IF( IPOS.LE.NFPPHY ) THEN
              IGGMAX = IGGMAX+1
              IGRIBIOGG(1,IGGMAX) = ICODE 
              IGRIBIOGG(3,IGGMAX) = 1
! writing out only if one of the following
              IF((ICODE.EQ.NGRBTCC ).OR.(ICODE.EQ.NGRB10U ).OR.
     &         (ICODE.EQ.NGRB10V ).OR.(ICODE.EQ.NGRB2T  ).OR.
     &         (ICODE.EQ.NGRB2D  ).OR.(ICODE.EQ.NGRBCCC ).OR.
     &         (ICODE.EQ.NGRBLCC ).OR.(ICODE.EQ.NGRBMCC ).OR.
     &         (ICODE.EQ.NGRBHCC ).OR.
     &         (ICODE.EQ.NGRBIEWS).OR.(ICODE.EQ.NGRBINSS).OR.
     &         (ICODE.EQ.NGRBISHF).OR.(ICODE.EQ.NGRBIE  ).OR.
     &         (ICODE.EQ.NGRBBV  ).OR.(ICODE.EQ.NGRBFAL ).OR.
     &         (ICODE.EQ.NGRBMSL ).OR.(ICODE.EQ.NGRBFSR ).OR.
     &         (ICODE.EQ.NGRBFLSR).OR.(ICODE.EQ.NGRBTCW ).OR.
     &         (ICODE.EQ.NGRBTCWV).OR.(ICODE.EQ.NGRBTCO3).OR.
     &         (ICODE.EQ.NGRB149).OR.(ICODE.EQ.NGRB150).OR.
     &         (ICODE.EQ.NGRB153).OR.(ICODE.EQ.NGRB154).OR.
     &         (ICODE.EQ.NGRB159).OR.(ICODE.EQ.NGRB194).OR.
     &         (ICODE.EQ.NGRB241).OR.(ICODE.EQ.NGRB242).OR.
     &         (ICODE.EQ.NGRB249).OR.(ICODE.EQ.NGRB189).OR.
     &         (ICODE.LE.119)) THEN
                IGRIBIOGG(3,IGGMAX) = 0
              ENDIF          

              IFLDPT(IGGMAX) = JFLD
              IFLDGB(IGGMAX) = ICODE    
            ELSE
              WRITE(NULOUT,'(A,I3.3)')
     &         ' FIELD IN BUFFER BUT PP NOT REQUESTED ...',ICODE           
            ENDIF
          ENDIF
          
        ENDDO

! Now determine which nodes will be responsible for performing output
! using a simple modulo function

        DO J=1,IGGMAX
          IGRIBIOGG(2,J) = MOD(J-1,ISTROUT)+1
        ENDDO

        IJUMP = MIN(NFPRGPL,NFPROMAL)

        IF(.NOT.LFDBOP .AND. IGGMAX.GT.0 ) THEN
          CLFNGG = ' '
          CLR1 = CFNGG(1:5)
          CLR2 = CFNGG(6:9)
          CLR3 = 'ICMFP'
          IF (LINC) THEN
            IINC = NINT(REAL(NSTEP)*TSTEP/3600.)
          ELSE
            IINC = NSTEP
          ENDIF
          IF (NSTEP.LT.0) THEN
            IF( LFPSPEC ) THEN
              WRITE(CLFNGG,'(A5,A4,I5.4)') CLR3,CLR2,NSTEP
            ELSE
              WRITE(CLFNGG,'(A5,A4,I5.4)') CLR1,CLR2,NSTEP
            ENDIF
          ELSE
            IF( LFPSPEC ) THEN
              WRITE(CLFNGG,'(A5,A4,''+'',I6.6)') CLR3,CLR2,IINC
            ELSE
              WRITE(CLFNGG,'(A5,A4,''+'',I6.6)') CLR1,CLR2,IINC
            ENDIF
          ENDIF
          IF( .NOT.LSPLITOUT .AND. MYPROC.EQ.1 )THEN
            IF( LFPSPEC ) THEN
              CALL PBOPEN(IUNITGG,CLFNGG,CLMODE,IERR)
              IF( IERR.NE.0 )THEN
                WRITE(NULERR,'(2A,I6)')
     &           ' WRMLFP: GG ERROR ON PBOPEN.1 CALL ',CLFNGG,IERR
                CALL ABOR1(' WRMLFP: GG ERROR ON PBOPEN.1 CALL')
              ENDIF
            ELSE
              CALL PBOPEN(IUGG,CLFNGG,CLMODE,IERR)
              IF( IERR.NE.0 )THEN
                WRITE(NULERR,'(2A,I6)')
     &           ' WRMLFP: GG ERROR ON PBOPEN.1 CALL ',CLFNGG,IERR
                CALL ABOR1(' WRMLFP: GG ERROR ON PBOPEN.1 CALL')
              ENDIF
            ENDIF
          ENDIF
        ENDIF

        IF( LSPLITOUT )THEN
          IF( NFLDOUT.EQ.0 )THEN
            IFLDOUT = IGGMAX
          ELSE
            IFLDOUT = MIN(NFLDOUT,IGGMAX)
          ENDIF
          IF( NPROC.EQ.1 )THEN
            IFLDOUT = 1
          ENDIF
        ELSE
          IFLDOUT = 1
        ENDIF
        IFLDOUT=MAX(IFLDOUT,1)

        IFIELDST = IPT
        IFLDSCH  = NFPXFLD
        ICHUNKS  = (IFIELDST-1)/IFLDSCH+1

        DO JFLOOP=1,IGGMAX,IFLDOUT

! Send my part of each of the grid point fields to the respective
! output processor

          DO JF=JFLOOP,MIN(IGGMAX,JFLOOP+IFLDOUT-1)
            IGRIBCD = IGRIBIOGG(1,JF)
            IF( IGRIBIOGG(3,JF).NE.1 ) THEN
              IF(LMESSP) THEN
                II=0
                DO IST=1,NFPRGPL,IJUMP
                  IEND  = MIN(IST+IJUMP-1,NFPRGPL)
                  ISKIP = IEND-IST+1
                  DO J=IST,IEND
                    ZREAL(J) = 
     &               GPFPBUF(II*IJUMP+(IFLDPT(JF)-1)*ISKIP+J-IST+1)
                  ENDDO  
                  II = II+NFPPHYB
                ENDDO
              ELSE
                IBF = JF
                IEF = JF
                INF = 1
                IST = 0
                
                CALL EXTFPF(INF,INF,NFPPHYB,NIOFPP,NIOBFFPP,NBLIOFPP,
     &           LIOFPP,GPFPBUF,NLENPFPBL,NSTAPFPB,IFLDPT,IBF,
     &           NPCKFFPP,NEXPBFPP,ZREAL,NFPD1,1,.TRUE.)
              ENDIF       

!*       4.2   SCALINGS FOR ECMWF MARS ARCHIVING

              ZD1 = 0.07
              ZD2 = 0.21
              ZD3 = 0.72
              ZD4 = 1.89
              IF = JF
              IF    (IFLDGB(IF).EQ.NGRBSWL1 ) THEN
                ZSCALE = 1.0E-3
              ELSEIF(IFLDGB(IF).EQ.NGRBSD  ) THEN
                ZSCALE = 1.0E-3
              ELSEIF(IFLDGB(IF).EQ.NGRBLSP ) THEN
                ZSCALE = 1.0E-3
              ELSEIF(IFLDGB(IF).EQ.NGRBCP  ) THEN
                ZSCALE = 1.0E-3
              ELSEIF(IFLDGB(IF).EQ.NGRBSF  ) THEN
                ZSCALE = 1.0E-3
              ELSEIF(IFLDGB(IF).EQ.NGRBSWL2) THEN
                ZSCALE = 1.0E-3*ZD1/ZD2
              ELSEIF(IFLDGB(IF).EQ.NGRBSR  ) THEN
                ZSCALE = 1./RG
              ELSEIF(IFLDGB(IF).EQ.NGRBE   ) THEN
                ZSCALE = 1.0E-3
              ELSEIF(IFLDGB(IF).EQ.NGRBSWL3) THEN
                ZSCALE = 1.0E-3*ZD1/ZD3
              ELSEIF(IFLDGB(IF).EQ.NGRBSRC ) THEN
                ZSCALE = 1.0E-3
              ELSEIF(IFLDGB(IF).EQ.NGRBRO  ) THEN
                ZSCALE = 1.0E-3
              ELSEIF(IFLDGB(IF).EQ.NGRBSWL4) THEN
                ZSCALE = 1.0E-3*ZD1/ZD4
              ELSEIF(IFLDGB(IF).EQ.NGRBCSF ) THEN
                ZSCALE = 1.0E-3
              ELSEIF(IFLDGB(IF).EQ.NGRBLSF ) THEN
                ZSCALE = 1.0E-3
              ELSEIF(IFLDGB(IF).EQ.NGRBFSR ) THEN
                ZSCALE = 1./RG
              ELSEIF(IFLDGB(IF).EQ.NGRBSDOR) THEN
                ZSCALE = 1./RG
              ELSE
                ZSCALE = 1.0
              ENDIF
              IF(ZSCALE.NE.1.0) THEN
                DO J=1,NFPRGPL
                  ZREAL(J) = ZREAL(J)*ZSCALE
                ENDDO  
              ENDIF

              CALL OSNDGPFFP(ZREAL,IGRIBCD,0,IGRIBIOGG(2,JF))
              
            ENDIF
            
          ENDDO

! For those grid point fields my processor is assigned to output,
! gather the field from all the processors, and then output.

          DO JF=JFLOOP,MIN(IGGMAX,JFLOOP+IFLDOUT-1)

            IF( IGRIBIOGG(2,JF).EQ.MYPROC )THEN

              IGRIBCD = IGRIBIOGG(1,JF)
              IF( IGRIBIOGG(3,JF).NE.1 ) THEN

                IF(.NOT.LFDBOP) THEN
                  IF( LSPLITOUT )THEN
                    IFNLEN=INDEX(CLFNGG,' ')-1
                    WRITE(CLGGXTRA,'(A,I3.3)') '.',IGRIBCD
                    CLFLNAM=CLFNGG(1:IFNLEN)//CLGGXTRA
                    CALL PBOPEN(IUGG,CLFLNAM,CLMODE,IERR)
                    IF( IERR.NE.0 )THEN
                      WRITE(NULERR,'(2A,I6)')
     &               ' WRMLFP: GG ERROR ON PBOPEN.2 CALL ',CLFNGG,IERR
                      CALL ABOR1(' WRMLFP: GG ERROR ON PBOPEN.2 CALL')
                    ENDIF
                  ENDIF
                ENDIF
                
                CALL ORCVGPFFP(ZBUF,ZREAL,IGRIBCD,0)

!*       4.3   WRITE SURFACE FIELDS

                CALL MODMSEC(IGRIBCD,0,'GG','SFC',ZFPDAT)
                CALL GRIBEX(MSEC0,MSEC1,MSEC2GG,SSEC2,MSEC3,SSEC3,MSEC4,
     &           ZBUF,ILENG,IGRIG,ILENG,IWORD,'C',IERR)
                
                IF (IERR.GT.0) THEN
                  WRITE(NULERR,'(A,I3)')
     &             ' RETURN CODE FOR GRIBEX ',IERR
                  CALL ABOR1(' PB IN WRMLFP (GRIBEX) ') 
                ENDIF
                
                IF(LFDBOP) THEN
                  WRITE(CLPAR,'(I3.3)') MSEC1(6)
                  ISTAT = ISETVALFDB(NFDBREF,'parameter',CLPAR)
                  WRITE(CLEVEL,'(I4.4)') 0
                  ISTAT = ISETVALFDB(NFDBREF,'level',CLEVEL)
                  ISTAT = IWRITEFDB(NFDBREF,IGRIG,IWORD)
                  IF(ISTAT.NE.0) THEN
                    WRITE(NULERR,'(A,I4)') ' IWRITEFDB RETURNS ',ISTAT
                    CALL ABOR1('WRMLFP 4.3')
                  ENDIF   
                ELSE
                  IF( LFPSPEC ) THEN
!     skip writing of orography here
                    IF( IGRIBCD.NE.NGRBZ ) THEN
                      CALL PBWRITE(IUNITGG,IGRIG,IWORD*NINTLEN,IERR)
                    ENDIF
                  ELSE
                    CALL PBWRITE(IUGG,IGRIG,IWORD*NINTLEN,IERR)
                  ENDIF
                  IF( IERR.LT.0 )THEN
                    CALL ABOR1(' WRMLFP: GG ERROR ON PBWRITE CALL')
                  ENDIF
                  IF( LSPLITOUT )THEN
                    CALL PBCLOSE(IUGG,IERR)
                    IF( IERR.NE.0 )THEN
                      CALL ABOR1(' WRMLFP: GG ERROR ON PBCLOSE.1 CALL')
                    ENDIF
                  ENDIF
                ENDIF
              ENDIF
            ENDIF
          ENDDO

! Before going around again and sending more fields lets wait till
! all the processor are ready, in particular those that had to do
! output

          IF( NPROC.GT.1 )THEN
            CALL MPE_BARRIER(IERR)
            IF( IERR.NE.0 )THEN
              CALL ABOR1(' WRMLFP: GG ERROR IN MPE_BARRIER')
            ENDIF
          ENDIF

        ENDDO

        IF( .NOT. LFDBOP ) THEN
          IF( .NOT.LSPLITOUT .AND. MYPROC.EQ.1 .AND. IGGMAX.GT.0 )THEN
            IF( LFPSPEC ) THEN
              CALL PBCLOSE(IUNITGG,IERR)
              IF( IERR.NE.0 )THEN
                CALL ABOR1(' WRMLFP: GG ERROR ON PBCLOSE.2 CALL')
              ENDIF
            ELSE
              CALL PBCLOSE(IUGG,IERR)
              IF( IERR.NE.0 )THEN
                CALL ABOR1(' WRMLFP: GG ERROR ON PBCLOSE.2 CALL')
              ENDIF
            ENDIF
          ENDIF
        ENDIF

      ENDIF  

!     ---------------------------------------------------------------

      IF (LLPHY.AND.(NFPPHY).GT.0) THEN
        DEALLOCATE(IFLDGB)
        DEALLOCATE(IFLDPT)
        DEALLOCATE(IGRIBIOGG)
      ENDIF      

      RETURN
      END SUBROUTINE WRMLFPL

