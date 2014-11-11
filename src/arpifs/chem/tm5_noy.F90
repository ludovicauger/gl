SUBROUTINE TM5_NOy_mass_init(KIDIA, KFDIA, KLON, PY0)


!**   DESCRIPTION 
!     ----------
!
!   Part of TM5 routines for IFS chemistry: 
!--------------------------------------------------------------------------
!
!*** SCALING OF NOx, which has changed due to transport/deposition
!
!--------------------------------------------------------------------------
!
!
!
!**   INTERFACE.
!     ----------
!          *TM5_NOy_mass_init* IS CALLED FROM *CHEM_tm5*.

! INPUTS:
! -------
! KIDIA :  Start of Array  
! KFDIA :  End  of Array 
! KLON  :  Length of Arrays 
! PY0(KLON,NCHEM)        : initial volume ratios OF TRACERS           (mol/mol)
!
!
! OUTPUTS:
! -------
! PY0 (KLON,NCHEM)        : final   volume ratios OF TRACERS           (mol/mol)
!
! LOCAL:
! -------
!
!
!     AUTHOR.
!     -------
!        VINCENT HUIJNEN    *KNMI*
!        TM5-community    
!
!     MODIFICATIONS.
!     --------------
!        ORIGINAL : 2009-09-08



USE PARKIND1 , ONLY : JPIM     ,JPRB
USE YOMHOOK  , ONLY : LHOOK,   DR_HOOK
USE YOMLUN   , ONLY : NULOUT, NULERR 
USE YOM_YGFL , ONLY : NCHEM , YCHEM
USE TM5_CHEM_MODULE, ONLY : INO,INO2,INO3,IN2O5,IHNO4,INOx

IMPLICIT NONE

!-----------------------------------------------------------------------
!*       0.1  ARGUMENTS
!             ---------

INTEGER(KIND=JPIM),INTENT(IN) :: KIDIA , KFDIA , KLON
REAL(KIND=JPRB),INTENT(INOUT) :: PY0(KLON,NCHEM)   ! initial concentrations

! * LOCAL 
REAL(KIND=JPRB)    :: ZHOOK_HANDLE
REAL(KIND=JPRB)    :: ZFNOY,ZFNOYMAX

! * counters
INTEGER(KIND=JPIM) :: JL

!-----------------------------------------------------------------------
!-----------------------------------------------------------------------
!-----------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('TM5_NOY_MASS_INIT',0,ZHOOK_HANDLE )

ZFNOYMAX=0.0_JPRB
DO JL=KIDIA,KFDIA
    PY0(JL,ino)  =max(1e-3_JPRB,PY0(JL,ino))
    PY0(JL,ino2) =max(1e-3_JPRB,PY0(JL,ino2))
    PY0(JL,ino3) =max(1e-3_JPRB,PY0(JL,ino3))
    PY0(JL,in2o5)=max(1e-3_JPRB,PY0(JL,in2o5))
    PY0(JL,ihno4)=max(1e-3_JPRB,PY0(JL,ihno4))   
    ZFNOY=PY0(JL,ino)+PY0(JL,ino2)+PY0(JL,ino3)+2._JPRB*PY0(JL,in2o5)+PY0(JL,ihno4)   
    ZFNOY=PY0(JL,inox)/ZFNOY
    PY0(JL,ino)  =ZFNOY*PY0(JL,ino)
    PY0(JL,ino2) =ZFNOY*PY0(JL,ino2)
    PY0(JL,ino3) =ZFNOY*PY0(JL,ino3)
    PY0(JL,in2o5)=ZFNOY*PY0(JL,in2o5)
    PY0(JL,ihno4)=ZFNOY*PY0(JL,ihno4)
    ZFNOYMAX = MAX(ZFNOYMAX,abs(1_JPRB - ZFNOY)) 
ENDDO
IF (ZFNOYMAX >0.05) WRITE(NULOUT,'(a30,f10.2,f10.2)')'TM5_noy init max change, %',ZFNOYMAX*100_JPRB,ZFNOY

IF (LHOOK) CALL DR_HOOK('TM5_NOY_MASS_INIT',1,ZHOOK_HANDLE )

end subroutine TM5_NOy_mass_init






SUBROUTINE TM5_NOy_mass_end(KIDIA, KFDIA, KLON, PY0,PY,PVD,PDT)


!**   DESCRIPTION 
!     ----------
!
!   Part of TM5 routines for IFS chemistry: 
!--------------------------------------------------------------------------
!
!*** Update of NOx, due to chemistry ; assure mass conservation of noy due to chemical solver
!
!--------------------------------------------------------------------------
!
!
!
!**   INTERFACE.
!     ----------
!          *TM5_NOy_mass_init* IS CALLED FROM *CHEM_tm5*.

! INPUTS:
! -------
! KIDIA :  Start of Array  
! KFDIA :  End  of Array 
! KLON  :  Length of Arrays 
! PDT   :   time step in seconds
! PVD    :   deposition rate (in s-1)
! PY0(KLON,NCHEM)        : initial number OF TRACER molec        (molec)
!
!
! OUTPUTS:
! -------
! Y (KLON,NCHEM+3)        : final number OF TRACER molec          (molec)
!
! LOCAL:
! -------
!
!
!     AUTHOR.
!     -------
!        VINCENT HUIJNEN    *KNMI*
!        TM5-community    
!
!     MODIFICATIONS.
!     --------------
!        ORIGINAL : 2009-09-08



USE PARKIND1 , ONLY : JPIM     ,JPRB
USE YOMHOOK  , ONLY : LHOOK,   DR_HOOK
USE YOMLUN   , ONLY : NULOUT, NULERR 
USE YOM_YGFL , ONLY : NCHEM , YCHEM
USE TM5_CHEM_MODULE, ONLY : INO,INO2,INO3,IN2O5,IHNO4,INOx, IORGNTR,IPAN,IHNO3

IMPLICIT NONE

!-----------------------------------------------------------------------
!*       0.1  ARGUMENTS
!             ---------

INTEGER(KIND=JPIM),INTENT(IN) :: KIDIA , KFDIA , KLON
REAL(KIND=JPRB),INTENT(IN)    :: PY0(KLON,NCHEM)    ! initial concentrations
REAL(KIND=JPRB),INTENT(INOUT) :: PY(KLON,NCHEM+3)   ! final concentrations
REAL(KIND=JPRB),INTENT(IN)    :: PVD(KLON,NCHEM)   ! deposition rates
REAL(KIND=JPRB),INTENT(IN)    :: PDT

! * LOCAL 
REAL(KIND=JPRB)    ::  ZHOOK_HANDLE
INTEGER(KIND=JPIM) ::  IMAX
REAL(KIND=JPRB)    ::  ZNCORMAX,ZNCORAV,ZTOTN,ZTOTN0,ZFNOY,ZFNOY1
REAL(KIND=JPRB)    ::  ZNCORR,ZNCORR1,ZNCORR2,ZNCORR3, ZTOTDEP,ZTOTEMI
logical            ::  LLNERR

      
! * counters
INTEGER(KIND=JPIM) :: JL

!-----------------------------------------------------------------------
!-----------------------------------------------------------------------
!-----------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('TM5_NOY_MASS_END',0,ZHOOK_HANDLE )


ZNCORMAX=0._JPRB
ZNCORAV=0._JPRB
LLNERR=.false.
IMAX = 0_JPIM

DO JL=KIDIA,KFDIA

  IMAX = IMAX + 1 
  !
  !** Guarantee exact mass conservation of NOY 
  !   (this may matter a few percent)
  ! 
  ZFNOY=PY(JL,ino)+PY(JL,ino2)+PY(JL,ino3)+2.*PY(JL,in2o5)+PY(JL,ihno4)
  !
  ! deposition may be applied in chemistry (ebi) 
  !
  
   ZTOTDEP = (PY(JL,ino) *PVD(JL,ino )  + &
    &  PY(JL,ino2)*PVD(JL,ino2)  + &
    &  PY(JL,ino3)*PVD(JL,ino3)  + &
    &  PY(JL,ihno3)*PVD(JL,ihno3)  + &
    &  PY(JL,ipan)*PVD(JL,ipan)  + &
    &  PY(JL,iorgntr)*PVD(JL,iorgntr)  + &
    &  2*PY(JL,in2o5)*PVD(JL,in2o5)  + &
    &  PY(JL,ihno4)*PVD(JL,ihno4) )*PDT 
  !
  ! currently NO emission is not applied in chemistry (ebi) 
  !
  ZTOTEMI = 0.0_JPRB

   ! if NOx is a 'real' tracer then do the following:
   ! ZTOTN0=PY0(JL,inox)+PY0(JL,ihno3)+PY0(JL,ipan)+ &
   !  &  PY0(JL,iorgntr) + ZTOTEMI -  ZTOTDEP  
   ! for now, compute NOx from constituents:
   ZTOTN0=PY0(JL,ino)+PY0(JL,ino2)+PY0(JL,ino3)+2.*PY0(JL,in2o5)+PY0(JL,ihno4)+ &
     &  PY0(JL,ihno3)+PY0(JL,ipan)+ &
     &  PY0(JL,iorgntr) + ZTOTEMI -  ZTOTDEP  
   
   ! note that emino is added here and the total deposition is subtracted
   !
   ! ZTOTN0 contains all nitrogen at beginning of timestep + nox emissions
   !
   !
   ! ZTOTN contains all nitrogen at end of timestep
   !
   ZTOTN=ZFNOY+PY(JL,ihno3)+PY(JL,ipan)+PY(JL,iorgntr)
   ! correction factor for all nitrogen compounds
   ZNCORR=ZTOTN-ZTOTN0

   IF ( ZTOTN < tiny(ZTOTN) ) CYCLE

   IF ( (abs(ZNCORR)/ZTOTN) > 0.05_JPRB ) THEN    !CMK changed from 0.1 to 0.05

      LLNERR=.true.
      
   ENDIF
   ! maximum and average correction factor in this loop
   ZNCORMAX=max(abs(ZNCORMAX),abs(ZNCORR/ZTOTN)) 
   ZNCORAV=ZNCORAV+abs(ZNCORR/ZTOTN)
   !
   ! first correct hno3, pan and organic nitrates 
   ! (as a group of reservoir tracers)
   ! 
   ZTOTN=PY(JL,ihno3)+PY(JL,ipan)+PY(JL,iorgntr)
   IF ( ZTOTN < tiny(ZTOTN) ) cycle
   ZNCORR1=PY(JL,ihno3)  *(1._JPRB-ZNCORR/ZTOTN)
   ZNCORR2=PY(JL,ipan)   *(1._JPRB-ZNCORR/ZTOTN)
   ZNCORR3=PY(JL,iorgntr)*(1._JPRB-ZNCORR/ZTOTN)
   PY(JL,ihno3)  =max(0._JPRB,ZNCORR1)
   PY(JL,ipan)   =max(0._JPRB,ZNCORR2)
   PY(JL,iorgntr)=max(0._JPRB,ZNCORR3)
   ZNCORR=ZNCORR1+ZNCORR2+ZNCORR3-PY(JL,ihno3)-PY(JL,ipan)- PY(JL,iorgntr)
   !
   ! the remainder is used to scale the noy components
   !
   ZFNOY1=(ZFNOY+ZNCORR)/ZFNOY
   PY(JL,ino)  =ZFNOY1*PY(JL,ino)
   PY(JL,ino2) =ZFNOY1*PY(JL,ino2)
   PY(JL,ino3) =ZFNOY1*PY(JL,ino3)
   PY(JL,in2o5)=ZFNOY1*PY(JL,in2o5)
   PY(JL,ihno4)=ZFNOY1*PY(JL,ihno4)
   PY(JL,inox)=PY(JL,ino)+PY(JL,ino2)+PY(JL,ino3)+ &
      & 2._JPRB*PY(JL,in2o5)+PY(JL,ihno4)

ENDDO

      IF ( LLNERR ) THEN
        WRITE (NULOUT,'("NOYmass: N-mass balance error, ncorr>5%  ")') 
        WRITE (NULOUT,'("  Maximum correction                     : ",f8.2)') ZNCORMAX
        WRITE (NULOUT,'("  Average correction in this loop (IMAX) : ",f8.2," (",i6,")")') ZNCORAV/IMAX, IMAX
      ENDIF


IF (LHOOK) CALL DR_HOOK('TM5_NOY_MASS_END',1,ZHOOK_HANDLE )

END SUBROUTINE TM5_NOy_mass_end
