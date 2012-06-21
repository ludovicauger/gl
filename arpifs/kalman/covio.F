      SUBROUTINE COVIO(KTYPIO)

!**** *COVIO*  - Manages I/O events in the Kalman filter

!     Purpose.
!     --------
!           Reinitializations and output during Kalman integration

!**   Interface.
!     ----------
!        *CALL* *COVIO(KTYPIO)

!     Explicit arguments :
!     --------------------
!        Input configuration specified by KTYPIO

!     Implicit arguments :
!     --------------------
!        Model state in VBZG, matrix RCOVK, trajectory in YOMSPT
!        Time NKALTIM in YOMKAL

!     Method.
!     -------
!        Calls according to KTYPIO
!        Filenames : COVINIxxx input covs, COVOUTxxx output covs,
!        KALOUT output fields in ascii,   XINIxxx input model state,
!        TRAOUTxxx output trajectory,      TRAINIxxx input traj
!        where xxx is the timestep count in NKALTIM.

!     Externals.
!     ----------
!        COVREAD,COVWRIT,COVOUT,COVSIGZ,BALADS,SPEREESM

!     Reference.
!     ----------
!        METEO-FRANCE/GMAP internal documentation

!     Author.
!     -------
!        Francois Bouttier *Meteo-France*

!     Modifications.
!     --------------
!        Original : 92-09-10 Francois Bouttier
!        Modified 94-09-06 F. Bouttier   update interface with BALADS
!        Modified 95-06-06 L. Isaksen    Reordering of spectral arrays
!        Modified 95-12-22 M.Hamrud    Change of ZTRA layout
!        Modified 95-10-12 F.veerse      add an argument to BALADS interface
!        Modified 96-04-04 L. Isaksen    add an argument to BALADS interface
!        Modified 98-08-10 by K. YESSAD: removal of LRPOLE option.
!         - removal of argument .FALSE. in 'CALL SPEREESM'.
!     ------------------------------------------------------------------

      USE YOMDIM   , ONLY : NDGL     ,NDLON    ,NFLSUR   ,NSMAX    ,
     &            NSPEC2   ,NS3D     ,NS2D     ,NUMP
      USE YOMCT0   , ONLY : NTSPL
      USE YOMCT1   , ONLY : NTRAJE
      USE YOMLUN   , ONLY : NULOUT   ,NULUSR2  ,NULUSR3
      USE YOMCVA   , ONLY : NVAFRE   ,VBZG
      USE YOMGEM   , ONLY : NSTAGP   ,NBDYSZ
      USE YOMKAL   , ONLY : NKALTIM  ,NKALDT
      USE YOMSP    , ONLY : SPA3     ,SPA2
      USE YOMSPT   , ONLY : SPECTRAJ
      USE YOMCST   , ONLY : RG
      USE YOMLAP   , ONLY : NASM0    ,NSPINDX
      USE YOMVWRK  , ONLY : NPCKFTR  ,NEXPBTR

      IMPLICIT LOGICAL(L)
      CHARACTER CLKTIM*3,CLTIT*16
      REAL ZVOR(NSPEC2),ZPHI(NSPEC2)
      REAL ZGDPT(NDLON,NDGL),ZTRA(NBDYSZ)
      REAL ZBUF3(NFLSUR,NSPEC2,NS3D,NTSPL),ZBUF2(NSPEC2,NS2D,NTSPL)
      REAL,ALLOCATABLE :: ZSPECBUF(:)

      INTERFACE
#include "fillb.h"
#include "emptb.h"
      END INTERFACE

!*    1. Output.
!        -------

      ALLOCATE (ZSPECBUF(SIZE(SPA3)+SIZE(SPA2)))
      WRITE(CLKTIM(1:3),'(I3.3)') NKALTIM

!     1.1 Write the covariance matrix

      IF (KTYPIO.EQ.11) THEN
        CLTIT='COVOUT'//CLKTIM
        WRITE(NULOUT,*) 'WRITE-OUT OF THE COVARIANCE MATRIX'
        WRITE(NULOUT,*) 'ON FILE ',CLTIT
        OPEN(NULUSR2,FILE=CLTIT,FORM='UNFORMATTED')
        CALL COVWRIT(NULUSR2)
        CLOSE(NULUSR2)
      ENDIF

!     1.2 Write the model state in z500 form

      IF (KTYPIO.EQ.12) THEN
        WRITE(NULOUT,*) 'WRITE-OUT OF THE MODEL STATE IN ASCII'
        WRITE(NULOUT,*) 'ON FILE KALOUT'
        DO J1=1,NVAFRE
          ZVOR(NSPINDX(J1))=VBZG(J1)
        ENDDO
        CALL BALADS(.FALSE.,1./RG,1,1,NUMP,
     &              NSMAX,NASM0,NSPEC2,ZVOR,ZPHI)
        CALL SPEREESM(1,1,ZPHI,ZTRA)
        DO JGL=1,NDGL
          DO JLON=1,NDLON
            ZGDPT(JLON,JGL)=5560.+ZTRA(JLON+NSTAGP(JGL))
          ENDDO
        ENDDO
        CALL COVOUT(NULUSR3,'model state z500(dat=step)',NKALTIM,ZGDPT)
      ENDIF

!     1.3 Write the standard error in z500 form

      IF (KTYPIO.EQ.13) THEN
        WRITE(NULOUT,*) 'WRITE-OUT OF THE STANDARD HEIGHT ERROR FIELD'
        WRITE(NULOUT,*) 'IN ASCII ON FILE KALOUT'
        CALL COVSIGZ(ZGDPT)
        CALL COVOUT(NULUSR3,'std. height error (m)  ',NKALTIM,ZGDPT)
      ENDIF

!     1.4 Write the trajectory on disk

      IF (KTYPIO.EQ.14) THEN
        CLTIT='TRAOUT'//CLKTIM
        WRITE(NULOUT,*) 'WRITE-OUT OF THE CURRENT TRAJECTORY'
        WRITE(NULOUT,*) 'ON FILE ',CLTIT
        IF (NTRAJE.NE.0) THEN
          CALL ABOR1('ERROR: TRAJECTORY MUST BE IN MEMORY')
        ENDIF
        WRITE(NULOUT,*) 'TIMESTEPS : ',NKALTIM,' to ',NKALTIM+NKALDT
        OPEN(NULUSR2,FILE=CLKTIM,FORM='UNFORMATTED')
        IS3 = SIZE(SPA3)
        IS2 = SIZE(SPA2)
        IS  = IS2+IS3
        DO JT=0,NKALDT
          DO JSPL=1,NTSPL
            ISTA = 1
            CALL EMPTB(IS,ZSPECBUF,SPECTRAJ(:,JT,JSPL),
     &       IS,ISTA,NPCKFTR,NEXPBTR)
            ZBUF3(:,:,:,JSPL)=
     &       RESHAPE(ZSPECBUF(1:IS3),SHAPE(ZBUF3(:,:,:,JSPL)))
            ZBUF2(:,:,JSPL)=
     &       RESHAPE(ZSPECBUF(IS3+1:IS),SHAPE(ZBUF2(:,:,JSPL)))
          ENDDO
          WRITE(NULUSR2) ZBUF3
          WRITE(NULUSR2) ZBUF2
        ENDDO
        CLOSE(NULUSR2)
      ENDIF

!*    2. Input.
!        ------


!     2.1 Read the covariance matrix

      IF (KTYPIO.EQ.21) THEN
        CLTIT='COVINI'//CLKTIM
        WRITE(NULOUT,*) 'REINITIALIZATION OF THE COVARIANCE MATRIX'
        WRITE(NULOUT,*) 'READ FROM FILE ',CLTIT
        OPEN(NULUSR2,FILE=CLTIT,FORM='UNFORMATTED')
        CALL COVREAD(NULUSR2)
        CLOSE(NULUSR2)
      ENDIF

!*    2.2 Read the model state in vorticity form

      IF (KTYPIO.EQ.22) THEN
        CLTIT='XINI'//CLKTIM
        WRITE(NULOUT,*) 'REINITIALIZATION OF THE MODEL STATE IN BINARY'
        WRITE(NULOUT,*) 'FROM FILE ',CLTIT
        OPEN(NULUSR2,FILE=CLTIT,FORM='UNFORMATTED')
        READ(NULUSR2) IDATE
        READ(NULUSR2) VBZG
        CLOSE(NULUSR2)
        WRITE(NULOUT,*) 'DATE=',IDATE
      ENDIF


!*    2.4 Read the trajectory into YOMSPT

      IF (KTYPIO.EQ.24) THEN
        CLTIT='TRAINI'//CLKTIM
        WRITE(NULOUT,*) 'READ THE CURRENT TRAJECTORY'
        WRITE(NULOUT,*) 'FROM FILE ',CLTIT
        IF (NTRAJE.NE.0) THEN
          CALL ABOR1('ERROR:TRAJECTORY MUST BE IN MEMORY (see YOMCT1)')
        ENDIF
        WRITE(NULOUT,*) 'TIMESTEPS : ',NKALTIM,' to ',NKALTIM+NKALDT
        OPEN(NULUSR2,FILE=CLTIT,FORM='UNFORMATTED')
        IS3 = SIZE(SPA3)
        IS2 = SIZE(SPA2)
        IS  = IS2+IS3
        DO JT=0,NKALDT
          READ(NULUSR2) ZBUF3
          READ(NULUSR2) ZBUF2
          DO JSPL=1,NTSPL
            ZSPECBUF(1:IS3) = RESHAPE(ZBUF3,SHAPE(ZSPECBUF(1:IS3)))
            ZSPECBUF(IS3+1:IS) =
     &       RESHAPE(ZBUF2,SHAPE(ZSPECBUF(IS3+1:IS)))
            ISTA = 1
            CALL FILLB(IS,ZSPECBUF,SPECTRAJ(:,JT,JSPL),
     &       IS,ISTA,NPCKFTR,NEXPBTR)
          ENDDO
        ENDDO
        CLOSE(NULUSR2)
      ENDIF
      DEALLOCATE (ZSPECBUF)

      RETURN
      END SUBROUTINE COVIO
