      SUBROUTINE COVOPOB(KPAC,KNDLOC,KNDWAG,KOBTODO)

!**** *COVOPOB*  - Prepare the observation operator for the analysis

!     Purpose.
!     --------
!           Assimilation with the Kalman Filter

!**   Interface.
!     ----------
!        *CALL* *COVOPOB(KPAC,KNDLOC,KNDWAG,KOBTODO)

!     Explicit arguments :
!     --------------------
!        input :
!        KPAC index of paquet to process
!        KNDLOC index of next train to process
!        KNDWAG index of next wagon in the train to process
!        output :
!        KNDLOC index of train to process next
!        KNDWAG index of wagon in the train to process next
!        KOBTODO actual number of observations to process in packet

!     Implicit arguments :
!     --------------------
!        input : observation arrays in YOMOBA and Canari pointers
!        output : in YOMCVA :
!                 VKAH observation operator,
!                 VKAR obs covariances,
!                 VKAZ innovation= obs minus model value

!     Method.
!     -------
!      1. Find a selected obs & increment counters
!         get its value, position and its std error for VKAR
!      2. Find the model counterpart using COBS
!         compute the innovation into VKAZ
!      3. Build the adjoint interpolator VKAH using COBSLAG

!     Externals.
!     ----------
!        CAIN,CAINAD,STEPO,STEPOAD,BALADS

!     Reference.
!     ----------
!        METEO-FRANCE/GMAP internal documentation

!     Author.
!     -------
!        Francois Bouttier *Meteo-France*

!     Modifications.
!     --------------
!        Original : 92-11-25 Francois Bouttier
!        Modified 94-09-06 F. Bouttier   Update interface with BALAD
!        Modified 95-06-06 L.Isaksen     Reordering of spectral arrays
!        Modified 95-12-22 M.Hamrud      Change of ZTRA layout
!        Modified 95-09-20 H.Jarvinen    New CMA- file format
!        Modified 95-10-12 F. Veerse     Add an argument to BALADS interface
!        Modified 96-04-04 L.Isaksen     Add an argument to BALADS interface
!        Modified 97-11-14 E.Andersson   GOM-Variables more flexible
!        Modified 98-08-10 by K. YESSAD: removal of LRPOLE option.
!         - removal of argument .FALSE. in 'CALL SPEREESM'.
!     ------------------------------------------------------------------

      USE YOMDIM   , ONLY : NDGL     ,NDLON    ,NFLEV    ,NFLSUR   ,
     &            NSMAX    ,NSPEC2   ,NS3D     ,NS2D     ,NUMP
      USE YOMLUN   , ONLY : NULOUT   ,NULUSR3
      USE YOMCST   , ONLY : RG
      USE YOMSP    , ONLY : SPA3     ,SPA2     ,SP5A3    ,SP5A2    ,
     &            SPVOR    ,SPSP
      USE YOMLAP   , ONLY : NASM0    ,NSPINDX  ,RLAPDI
      USE YOMGEM   , ONLY : NSTAGP   ,NBDYSZ
      USE YOMKAL   , ONLY : LVERBAN
      USE YOMKALO  , ONLY : NKALO
      USE YOMCVA   , ONLY : NVADIM   ,NOBPAC   ,VBZX     ,VBZG     ,
     &            VKAH     ,VKAR     ,VKAZ
      USE YOMOBA   , ONLY : ROBSAR   ,MOBPNT   ,MPROTP   ,MNBOTP
      USE YOMCOCTP , ONLY : NTEMP
      USE YOMCMHDR , ONLY : NCMHLN   ,NCMBLN   ,NCMNLV   ,NCMLAT   ,
     &            NCMLON
      USE YOMCMBDY , ONLY : NCMVNM   ,NCMFLG   ,NCMVAR   ,NCMOER
      USE YOMMVO   , ONLY :
     &            GOMU     ,GOMV     ,GOMT     ,GOMQ     ,
     &            GOMO3    ,GOMCLW   ,GOMCIW   ,GOMCC    ,
     &            GOSP     ,GOSTS    ,GOSWS    ,
     &            GOSSN    ,GOSZ0    ,GOSWL    ,
     &            LGOMU    ,LGOMV    ,LGOMT    ,LGOMQ     ,
     &            LGOMO3   ,LGOMCLW  ,LGOMCIW  ,LGOMCC   
      USE YOMANCS  , ONLY : RDEGREES
      USE YOMCAIN  , ONLY : CAIN     ,CAINAD   ,CAININAD
      USE SUB_SCAAS

      IMPLICIT LOGICAL(L)
      LOGICAL LLFOUND
      INTEGER KOBTODO
      REAL ZTRA(NBDYSZ),ZGDPT(NDLON,NDGL),ZPSI(NSPEC2)
#include "fcobs.h"

!*    1. Loop on obs in the packet
!        -------------------------

      IADWAG=1
      IF(LVERBAN) WRITE(NULOUT,*) 'Build obs operator no.',KPAC
      IF(KOBTODO.GT.NOBPAC) CALL ABOR1('KOBTODO cannot exceed NOBPAC')
      INDLOC=KNDLOC
      INDWAG=KNDWAG
      DO J1=1,NOBPAC
        DO J2=1,NOBPAC
          VKAR(J1,J2)=0.
        ENDDO
      ENDDO
      DO JOBS=1,KOBTODO
        IF(LVERBAN) 
     &   WRITE(NULOUT,*) '-----------------------------------'
        IF(LVERBAN) WRITE(NULOUT,*) 'Process obs no.',JOBS,' in packet'

!         1.1 Scan ROBSAR to find next active obs, if any

        LLFOUND=.FALSE.
        IF(INDLOC.LE.MNBOTP(NTEMP)) THEN
!         While-wend loop on INDLOC and LLFOUND
111       CONTINUE
          IADLOC = MOBPNT(MPROTP(NTEMP)+INDLOC)
          ICMHLN = INTREA(ROBSAR(IADLOC+NCMHLN))
          IBODLN = INTREA(ROBSAR(IADLOC+NCMBLN))
          IADWAG = IADLOC+ICMHLN+(INDWAG-1)*IBODLN
          IFLG=INTREA(ROBSAR(IADWAG+NCMFLG))
!cc      write for very detailed checking and huge listing !
!cc        WRITE(NULOUT,*) 'Scanning adress ',IADWAG,' FLG=',IFLG,
!cc     1    ' LOCO=',INDLOC,'  wagon=',INDWAG
          IF(IFLG.EQ.0) THEN
            LLFOUND=.TRUE.
          ELSE
            INDWAG=INDWAG+1
            IF(INDWAG.GT.INTREA(ROBSAR(IADLOC+NCMNLV))) THEN
              INDWAG=1
              INDLOC=INDLOC+1
            ENDIF
          ENDIF
          IF((.NOT.LLFOUND).AND.(INDLOC.LE.MNBOTP(NTEMP))) GOTO 111
        ENDIF

!         1.2 Case of an incomplete packet at the end the obs list

        IF(INDLOC.GT.MNBOTP(NTEMP)) THEN
          IF(LVERBAN) WRITE(NULOUT,*)
     &     ' There is nothing left in obs array.'
          VKAZ(JOBS)=0.
          DO JJ=1,NVADIM
            VKAH(JOBS,JJ)=0.
          ENDDO
        ELSE

!         1.3 Process the active obs pointed at by IADLOC/IADWAG

          ITYPE=INTREA(ROBSAR(IADWAG+NCMVNM))
          VKAZ(JOBS)=ROBSAR(IADWAG+NCMVAR)
          IF(ITYPE.EQ.1) VKAZ(JOBS)=VKAZ(JOBS)/RG
          ZSTD=ROBSAR(IADWAG+NCMOER)
          IF(ITYPE.EQ.1) ZSTD=ZSTD/RG
          VKAR(JOBS,JOBS)=ZSTD*ZSTD
          ZLAT=RDEGREES*ROBSAR(IADLOC+NCMLAT)
          ZLON=RDEGREES*ROBSAR(IADLOC+NCMLON)
          IF(LVERBAN) WRITE(NULOUT,*) 'train',INDLOC,
     &     ' wagon',INDWAG,' lon',ZLON,' lat',ZLAT,
     &     ' typ',ITYPE,' obsval=',VKAZ(JOBS),' std=',ZSTD

!*    2. Compute the model counterpart
!        -----------------------------


!         2.1 Inject model vorticity+z500 into SP5 arrays

          CALL CAIN (VBZG)
          CALL BALADS(.FALSE.,1./RG,1,1,NUMP,
     &     NSMAX,NASM0,NSPEC2,SPVOR,SPSP)
          SPSP(NASM0(0))=5560.
!       Move spect.arrays SPA into SP5A without altering trajectory
          DO JSPEC=1,NSPEC2
            DO JSUR=1,NFLSUR
              DO J3D=1,NS3D
                SP5A3(JSUR,JSPEC,J3D)=SPA3(JSUR,JSPEC,J3D)
              ENDDO
            ENDDO
            DO J2D=1,NS2D
              SP5A2(JSPEC,J2D)=SPA2(JSPEC,J2D)
            ENDDO
          ENDDO

!         2.2 Compute model values at 1 obs loc (U,V,z500) without OBSV

          NKALO=INDLOC
          CALL STEPO('0KD00F000')

!         2.3 get the result in YOMMVO: U in GOMU, V in GOMV,z500 in GOSP

          IF(ITYPE.EQ.1) THEN
            ZKAM=GOSP(INDLOC)
          ELSEIF(ITYPE.EQ.3) THEN
            ZKAM=GOMU(1,INDLOC)
          ELSEIF(ITYPE.EQ.4) THEN
            ZKAM=GOMV(1,INDLOC)
          ELSE
            WRITE(NULOUT,*) '****COBS ERROR: OBS TYPE NOT PROCESSED'
            ZKAM=999.
          ENDIF

!         2.4 Compute the innovation

          IF(ZKAM.NE.999.) THEN
            VKAZ(JOBS)=VKAZ(JOBS)-ZKAM
            IF(LVERBAN) WRITE(NULOUT,*)'Model value at obs location='
     &       ,ZKAM,' innovation=',VKAZ(JOBS)
          ELSE
            VKAZ(JOBS)=0.
          ENDIF

!*    3. Build the interpolator field
!        ----------------------------


!         3.0 Reset everything

          VBZX(:)=0.0
          CALL CAININAD (VBZX)
          DO JJ=1,NFLEV
            IF(LGOMU)   GOMU  (JJ,INDLOC)=0.
            IF(LGOMV)   GOMV  (JJ,INDLOC)=0.
            IF(LGOMT)   GOMT  (JJ,INDLOC)=0.
            IF(LGOMQ)   GOMQ  (JJ,INDLOC)=0.
            IF(LGOMO3)  GOMO3 (JJ,INDLOC)=0.
            IF(LGOMCLW) GOMCLW(JJ,INDLOC)=0.
            IF(LGOMCIW) GOMCIW(JJ,INDLOC)=0.
            IF(LGOMCC)  GOMCC (JJ,INDLOC)=0.
          ENDDO
          GOSP (INDLOC)=0.
          GOSTS(INDLOC)=0.
          GOSWS(INDLOC)=0.
          GOSSN(INDLOC)=0.
          GOSZ0(INDLOC)=0.
          GOSWL(INDLOC)=0.

!         3.1 Mark obs type in the vertical

          IF(ITYPE.EQ.1) THEN
            GOSP(INDLOC)=1.
          ELSEIF(ITYPE.EQ.3) THEN
            GOMU(1,INDLOC)=1.
          ELSEIF(ITYPE.EQ.4) THEN
            GOMV(1,INDLOC)=1.
          ELSE
            WRITE(NULOUT,*) '****COBSAD ERROR ON OBS TYPE: NULL OBS 
     &       OPER.'
          ENDIF

!         3.2 Adjoint : YOMMVO->COBSLAGAD->COBSAD->SPA3 for 1 obs

          NKALO=INDLOC
          CALL STEPOAD('0AA00F000')

!         3.3 Adjoint : SPA3/2->VBZX including z500 case

          IF(ITYPE.EQ.1)
     &     CALL BALADS(.FALSE.,1./RG,1,1,NUMP,
     &     NSMAX,NASM0,NSPEC2,SPSP,SPVOR)
          VBZX(:)=0.0
          CALL CAINAD (VBZX)
          IF(LVERBAN) THEN

!*        3.31 Rearrange from control variable form to state variable form

            DO JSP=1,NSPEC2
              ZPSI(JSP)=0.
            ENDDO
            III=0
            DO JN=0,NSMAX
              DO JM=-JN,JN
                III=III+1
                ZPSI(NSPINDX(III))=VBZX(III)*RLAPDI(JN)
              ENDDO
            ENDDO
            CALL SPEREESM(1,1,ZPSI,ZTRA)
            DO JGL=1,NDGL
              DO JLON=1,NDLON
                ZGDPT(JLON,JGL)=ZTRA(JLON+NSTAGP(JGL))
              ENDDO
            ENDDO
            CALL COVOUT(NULUSR3,'Obs operator/streamfct.   ',JOBS,ZGDPT)
            CALL SCAAS(NVADIM,VBZX,VBZG,ZCHK)
            WRITE(NULOUT,*) ' <Model,Obs oper>=',ZCHK
          ENDIF

!        3.4 Copy it into VKAH

          DO JS=1,NVADIM
            VKAH(JOBS,JS)=VBZX(JS)
          ENDDO

!       The End : increment to point to the next possible obs

          INDWAG=INDWAG+1
          IF(INDWAG.GT.INTREA(ROBSAR(IADLOC+NCMNLV))) THEN
            INDWAG=1
            INDLOC=INDLOC+1
          ENDIF
        ENDIF
      ENDDO

!*       4. Security
!           --------

      IF(KOBTODO.LT.NOBPAC) THEN
        DO JOBS=KOBTODO+1,NOBPAC
          VKAZ(JOBS)=0.
          DO JJ=1,NVADIM
            VKAH(JOBS,JJ)=0.
          ENDDO
        ENDDO
      ENDIF
      IF(LVERBAN) WRITE(NULOUT,*) '-----------------------------------'

      RETURN
      END SUBROUTINE COVOPOB
