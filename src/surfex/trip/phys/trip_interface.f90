!###################################################################
SUBROUTINE TRIP_INTERFACE (KLUOUT,KLON,KLAT,ORESTART,KYEAR,KMONTH,KTRIP,   &
                           PDURATION,PRUNOFF,PDRAIN,PEFLOOD,PPFLOOD,PIFLOOD)
USE PARKIND1, ONLY : JPRB
USE YOMHOOK , ONLY : LHOOK, DR_HOOK
!###################################################################
!
!!****  *TRIP*  
!!
!!    PURPOSE
!!    -------
!
!     Driver for the TRIP river routing.
!     Here, we call the physical and the diag routines     
!
!!      
!!    REFERENCE
!!    ---------
!!      
!!    AUTHOR
!!    ------
!!	B. Decharme     
!!
!!    MODIFICATIONS
!!    -------------
!!      Original    01/02/05 
!!      Modif.      28/05/08 
!-------------------------------------------------------------------------------
!
!*       0.     DECLARATIONS
!               ------------
!
USE MODD_TRIP_PAR,    ONLY : XRHOLW_T, XLV_T
USE MODD_TRIP_GRID_n, ONLY : XAREA
USE MODD_DIAG_TRIP_n
USE MODD_TRIP_n
!
!
USE MODI_TRIP
USE MODI_DIAG_TRIP_n
USE MODI_RESTART_TRIP_n
!
IMPLICIT NONE
!
!*      0.1    declarations of arguments
!
LOGICAL, INTENT(IN)                  :: ORESTART
!
INTEGER, INTENT(IN)                  :: KLON
INTEGER, INTENT(IN)                  :: KLAT
INTEGER, INTENT(IN)                  :: KLUOUT
INTEGER, INTENT(IN)                  :: KYEAR
INTEGER, INTENT(IN)                  :: KMONTH
INTEGER, INTENT(IN)                  :: KTRIP
!
REAL,    INTENT(IN)                  :: PDURATION
!
REAL, DIMENSION(KLON,KLAT), INTENT(INOUT)  :: PRUNOFF
REAL, DIMENSION(KLON,KLAT), INTENT(INOUT)  :: PDRAIN
!
REAL, DIMENSION(KLON,KLAT), INTENT(INOUT),OPTIONAL  :: PEFLOOD
REAL, DIMENSION(KLON,KLAT), INTENT(INOUT),OPTIONAL  :: PPFLOOD
REAL, DIMENSION(KLON,KLAT), INTENT(INOUT),OPTIONAL  :: PIFLOOD
!
!*      0.2    declarations of local variables
!
REAL, DIMENSION(:,:), ALLOCATABLE    :: ZGOUT          
REAL, DIMENSION(:,:), ALLOCATABLE    :: ZSOUT          
REAL, DIMENSION(:,:), ALLOCATABLE    :: ZSURF_STO_OLD  
REAL, DIMENSION(:,:), ALLOCATABLE    :: ZQDIS_OLD      
REAL, DIMENSION(:,:), ALLOCATABLE    :: ZGROUND_STO_OLD
REAL, DIMENSION(:,:), ALLOCATABLE    :: ZQGF_OLD       
REAL, DIMENSION(:,:), ALLOCATABLE    :: ZVEL           
REAL, DIMENSION(:,:), ALLOCATABLE    :: ZHS            
REAL, DIMENSION(:,:), ALLOCATABLE    :: ZVEL_OLD       
REAL, DIMENSION(:,:), ALLOCATABLE    :: ZHS_OLD        
REAL, DIMENSION(:,:), ALLOCATABLE    :: ZFLOOD_STO_OLD 
REAL, DIMENSION(:,:), ALLOCATABLE    :: ZFF_OLD        
REAL, DIMENSION(:,:), ALLOCATABLE    :: ZHF_OLD        
!
REAL, DIMENSION(:,:), ALLOCATABLE    :: ZQFR           
REAL, DIMENSION(:,:), ALLOCATABLE    :: ZQRF           
REAL, DIMENSION(:,:), ALLOCATABLE    :: ZVFIN
REAL, DIMENSION(:,:), ALLOCATABLE    :: ZVFOUT
REAL, DIMENSION(:,:), ALLOCATABLE    :: ZMEX
REAL, DIMENSION(:,:), ALLOCATABLE    :: ZMDEF
REAL, DIMENSION(:,:), ALLOCATABLE    :: ZHSF
REAL, DIMENSION(:,:), ALLOCATABLE    :: ZSIN
REAL, DIMENSION(:,:), ALLOCATABLE    :: ZSOURCE        
!
REAL, DIMENSION(:,:), ALLOCATABLE    :: ZQFR_OLD       
REAL, DIMENSION(:,:), ALLOCATABLE    :: ZQRF_OLD
REAL, DIMENSION(:,:), ALLOCATABLE    :: ZVFIN_OLD
REAL, DIMENSION(:,:), ALLOCATABLE    :: ZVFOUT_OLD
REAL, DIMENSION(:,:), ALLOCATABLE    :: ZMEX_OLD
REAL, DIMENSION(:,:), ALLOCATABLE    :: ZMDEF_OLD
REAL, DIMENSION(:,:), ALLOCATABLE    :: ZWF_OLD
REAL, DIMENSION(:,:), ALLOCATABLE    :: ZLF_OLD
REAL, DIMENSION(:,:), ALLOCATABLE    :: ZHSF_OLD
REAL, DIMENSION(:,:), ALLOCATABLE    :: ZQIN_OLD
REAL, DIMENSION(:,:), ALLOCATABLE    :: ZSOURCE_OLD        
!
INTEGER :: JTSTEP, ITRIP_TSTEP
!
!-------------------------------------------------------------------------------
! Allocate local variables
!-------------------------------------------------------------------------------
!
REAL(KIND=JPRB) :: ZHOOK_HANDLE
IF (LHOOK) CALL DR_HOOK('TRIP_INTERFACE',0,ZHOOK_HANDLE)
ALLOCATE(ZGOUT        (KLON,KLAT))
ALLOCATE(ZSOUT        (KLON,KLAT))
ALLOCATE(ZSIN         (KLON,KLAT))
ALLOCATE(ZSURF_STO_OLD(KLON,KLAT))
ALLOCATE(ZQDIS_OLD    (KLON,KLAT))
!
ZGOUT        (:,:) = 0.0
ZSIN         (:,:) = 0.0
ZSOUT        (:,:) = 0.0
ZSURF_STO_OLD(:,:) = XDIAG_SURF_STO
ZQDIS_OLD    (:,:) = XDIAG_QDIS
!
IF(LTRIP_DIAG_MISC)THEN
  ALLOCATE(ZQIN_OLD(KLON,KLAT))
  ZQIN_OLD(:,:) = XDIAG_QIN
ELSE
  ALLOCATE(ZQIN_OLD(0,0))
ENDIF
!
IF(CGROUNDW/='DEF')THEN
   ALLOCATE(ZGROUND_STO_OLD(KLON,KLAT))
   ALLOCATE(ZQGF_OLD       (KLON,KLAT))
   ZGROUND_STO_OLD(:,:) = XDIAG_GROUND_STO
   ZQGF_OLD       (:,:) = XDIAG_QGF
ELSE
   ALLOCATE(ZGROUND_STO_OLD(0,0))     
   ALLOCATE(ZQGF_OLD       (0,0))     
ENDIF
!
IF(CVIT=='VAR')THEN
  ALLOCATE(ZVEL    (KLON,KLAT))
  ALLOCATE(ZHS     (KLON,KLAT))
  ALLOCATE(ZVEL_OLD(KLON,KLAT))
  ALLOCATE(ZHS_OLD (KLON,KLAT))
  ZVEL    (:,:) = 0.0
  ZHS     (:,:) = 0.0
  ZVEL_OLD(:,:) = XDIAG_VEL
  ZHS_OLD (:,:) = XDIAG_HS
ELSE
  ALLOCATE(ZVEL    (0,0))
  ALLOCATE(ZHS     (0,0))
  ALLOCATE(ZVEL_OLD(0,0))
  ALLOCATE(ZHS_OLD (0,0))
ENDIF
!
IF(LFLOODT)THEN
!        
  ALLOCATE(ZSOURCE       (KLON,KLAT))
  ALLOCATE(ZQFR          (KLON,KLAT))
  ALLOCATE(ZQRF          (KLON,KLAT))
  ALLOCATE(ZVFIN         (KLON,KLAT))
  ALLOCATE(ZVFOUT        (KLON,KLAT))
  ALLOCATE(ZMEX          (KLON,KLAT))
  ALLOCATE(ZMDEF         (KLON,KLAT))
  ALLOCATE(ZHSF          (KLON,KLAT)) 
  ALLOCATE(ZFLOOD_STO_OLD(KLON,KLAT))
  ALLOCATE(ZFF_OLD       (KLON,KLAT))
  ALLOCATE(ZHF_OLD       (KLON,KLAT))
!  
  ZSOURCE       (:,:) = 0.0
  ZQFR          (:,:) = 0.0
  ZQRF          (:,:) = 0.0
  ZVFIN         (:,:) = 0.0
  ZVFOUT        (:,:) = 0.0
  ZMEX          (:,:) = 0.0
  ZMDEF         (:,:) = 0.0
  ZHSF          (:,:) = 0.0
  ZFLOOD_STO_OLD(:,:) = XDIAG_FLOOD_STO
  ZFF_OLD       (:,:) = XDIAG_FF
  ZHF_OLD       (:,:) = XDIAG_HF
!
  IF(LTRIP_DIAG_MISC)THEN
    ALLOCATE(ZQFR_OLD      (KLON,KLAT))
    ALLOCATE(ZQRF_OLD      (KLON,KLAT))
    ALLOCATE(ZVFIN_OLD     (KLON,KLAT))
    ALLOCATE(ZVFOUT_OLD    (KLON,KLAT))
    ALLOCATE(ZMEX_OLD      (KLON,KLAT))
    ALLOCATE(ZMDEF_OLD     (KLON,KLAT))
    ALLOCATE(ZWF_OLD       (KLON,KLAT))
    ALLOCATE(ZLF_OLD       (KLON,KLAT))
    ALLOCATE(ZHSF_OLD      (KLON,KLAT))
    ALLOCATE(ZSOURCE_OLD   (KLON,KLAT))
    ZQFR_OLD      (:,:) = XDIAG_QFR
    ZQRF_OLD      (:,:) = XDIAG_QRF
    ZVFIN_OLD     (:,:) = XDIAG_VFIN
    ZVFOUT_OLD    (:,:) = XDIAG_VFOUT
    ZMEX_OLD      (:,:) = XDIAG_MEX
    ZMDEF_OLD     (:,:) = XDIAG_MDEF
    ZWF_OLD       (:,:) = XDIAG_WF
    ZLF_OLD       (:,:) = XDIAG_LF
    ZHSF_OLD      (:,:) = XDIAG_HSF
    ZSOURCE_OLD   (:,:) = XDIAG_SOURCE
  ELSE
    ALLOCATE(ZQFR_OLD      (0,0))
    ALLOCATE(ZQRF_OLD      (0,0))
    ALLOCATE(ZVFIN_OLD     (0,0))
    ALLOCATE(ZVFOUT_OLD    (0,0))
    ALLOCATE(ZMEX_OLD      (0,0))
    ALLOCATE(ZMDEF_OLD     (0,0))
    ALLOCATE(ZWF_OLD       (0,0))
    ALLOCATE(ZLF_OLD       (0,0))
    ALLOCATE(ZHSF_OLD      (0,0))
    ALLOCATE(ZSOURCE_OLD   (0,0))
  ENDIF
!
ELSE
  ALLOCATE(ZSOURCE       (0,0))
  ALLOCATE(ZQFR          (0,0))
  ALLOCATE(ZQRF          (0,0))
  ALLOCATE(ZVFIN         (0,0))
  ALLOCATE(ZVFOUT        (0,0))
  ALLOCATE(ZMEX          (0,0))
  ALLOCATE(ZMDEF         (0,0))
  ALLOCATE(ZHSF          (0,0))  
  ALLOCATE(ZFLOOD_STO_OLD(0,0))
  ALLOCATE(ZFF_OLD       (0,0))
  ALLOCATE(ZHF_OLD       (0,0))
  ALLOCATE(ZQFR_OLD      (0,0))
  ALLOCATE(ZQRF_OLD      (0,0))
  ALLOCATE(ZVFIN_OLD     (0,0))
  ALLOCATE(ZVFOUT_OLD    (0,0))
  ALLOCATE(ZMEX_OLD      (0,0))
  ALLOCATE(ZMDEF_OLD     (0,0))
  ALLOCATE(ZWF_OLD       (0,0))
  ALLOCATE(ZLF_OLD       (0,0))
  ALLOCATE(ZHSF_OLD      (0,0))
  ALLOCATE(ZSOURCE_OLD   (0,0))
ENDIF
!
!-------------------------------------------------------------------------------
!Put ISBA variables in TRIP dimension (kg/m² --> kg/s)
!-------------------------------------------------------------------------------
!
WHERE(XLEN(:,:)>0.0)
     PRUNOFF(:,:) = PRUNOFF(:,:) * XAREA(:,:) / XTSTEP_COUPLING
     PDRAIN (:,:) = PDRAIN (:,:) * XAREA(:,:) / XTSTEP_COUPLING
ENDWHERE
!
IF(LFLOODT)THEN
!
  IF(PRESENT(PIFLOOD).AND.PRESENT(PEFLOOD).AND.PRESENT(PPFLOOD))THEN
    WHERE(XLEN(:,:)>0.0)
          PIFLOOD(:,:) = PIFLOOD(:,:) * XAREA(:,:) / XTSTEP_COUPLING
          PEFLOOD(:,:) = PEFLOOD(:,:) * XAREA(:,:) /(XTSTEP_COUPLING * XLV_T)
          PPFLOOD(:,:) = PPFLOOD(:,:) * XAREA(:,:) / XTSTEP_COUPLING
          ZSOURCE(:,:) = PPFLOOD(:,:) - PIFLOOD(:,:) - PEFLOOD(:,:)
    ENDWHERE
  ELSE
    WRITE(KLUOUT,*)'!!!!!Probleme when you call the coupling_trip_n.f90 routine!!!!'
    STOP 
  ENDIF
! 
  WHERE(XFFLOOD(:,:)==1.0)
        PRUNOFF(:,:) = PRUNOFF(:,:) + ZSOURCE(:,:)
        ZSOURCE(:,:) = 0.0
  ENDWHERE
!
ENDIF
!
!-------------------------------------------------------------------------------
!Call physical routines
!-------------------------------------------------------------------------------
!
ITRIP_TSTEP = INT(XTSTEP_COUPLING/XTRIP_TSTEP)
!
DO JTSTEP=1,ITRIP_TSTEP
!   
! * TRIP time step loop
!
   CALL TRIP(KLUOUT,CGROUNDW,CVIT,LFLOODT,LPRINT_TRIP,        &
             XTRIP_TSTEP,IGRCN,ISEQ,INEXTX,INEXTY,ISEQMAX,    &
             XTAUG,XAREA,XLEN,XFLOOD_LEN,XSLOPEBED,XWIDTH,XN, &
             XN_FLOOD,XHC_BED,XWFLOOD,XTAB_F,XTAB_H,XTAB_VF,  &
             PDRAIN,PRUNOFF,ZSOURCE,XGROUND_STO,XSURF_STO,    &
             XFLOOD_STO,ZSOUT,ZGOUT,ZHS,XHFLOOD,ZVEL,         &
             XFFLOOD,ZQFR,ZQRF,ZVFIN,ZVFOUT,ZMEX,ZMDEF,       &
             ZHSF,ZSIN,KTRIP,JTSTEP,ITRIP_TSTEP               )
!
! * Actualisation of diagnostic variables   
!        
   WHERE(XLEN>0.0) XDIAG_QDIS(:,:) = XDIAG_QDIS(:,:) + ZSOUT(:,:) * XTRIP_TSTEP / XRHOLW_T
!           
   IF(LTRIP_DIAG_MISC)THEN
     WHERE(XLEN>0.0) XDIAG_QIN (:,:) = XDIAG_QIN (:,:) + ZSIN (:,:) * XTRIP_TSTEP / XRHOLW_T
   ENDIF
!   
   IF(CGROUNDW/='DEF')THEN
     WHERE(XLEN(:,:)>0.0)XDIAG_QGF(:,:) = XDIAG_QGF(:,:)  + ZGOUT(:,:) * XTRIP_TSTEP / XRHOLW_T
   ENDIF
!
   IF(LFLOODT.AND.LTRIP_DIAG_MISC)THEN
     WHERE(XLEN(:,:)>0.0)
           XDIAG_QFR(:,:) = XDIAG_QFR(:,:) + ZQFR(:,:) * XTRIP_TSTEP / XRHOLW_T
           XDIAG_QRF(:,:) = XDIAG_QRF(:,:) + ZQRF(:,:) * XTRIP_TSTEP / XRHOLW_T
     ENDWHERE
   ENDIF
!
ENDDO ! * End TRIP time step loop
!
WHERE(XLEN(:,:)>0.0)XDIAG_SURF_STO(:,:) = XDIAG_SURF_STO(:,:) + XSURF_STO(:,:) / XAREA(:,:)
!
IF(CGROUNDW/='DEF')THEN
  WHERE(XLEN(:,:)>0.0) XDIAG_GROUND_STO(:,:) = XDIAG_GROUND_STO(:,:) + XGROUND_STO(:,:) / XAREA(:,:)
ENDIF
!
IF(CVIT=='VAR')THEN
  WHERE(XLEN(:,:)>0.0)
        XDIAG_VEL(:,:) = XDIAG_VEL(:,:) + ZVEL(:,:)
        XDIAG_HS (:,:) = XDIAG_HS (:,:) + ZHS (:,:)
  ENDWHERE
ENDIF

IF(LFLOODT)THEN
!          
  WHERE(XLEN(:,:)>0.0)
       XDIAG_FLOOD_STO(:,:) = XDIAG_FLOOD_STO(:,:) + XFLOOD_STO(:,:) / XAREA(:,:)
       XDIAG_FF       (:,:) = XDIAG_FF       (:,:) + XFFLOOD (:,:)
       XDIAG_HF       (:,:) = XDIAG_HF       (:,:) + XHFLOOD (:,:)
  ENDWHERE
!
  IF(LTRIP_DIAG_MISC)THEN
    WHERE(XLEN(:,:)>0.0)
          XDIAG_VFIN  (:,:) = XDIAG_VFIN  (:,:) + ZVFIN     (:,:)
          XDIAG_VFOUT (:,:) = XDIAG_VFOUT (:,:) + ZVFOUT    (:,:)
          XDIAG_MEX   (:,:) = XDIAG_MEX   (:,:) + ZMEX      (:,:) / XAREA(:,:)
          XDIAG_MDEF  (:,:) = XDIAG_MDEF  (:,:) + ZMDEF     (:,:) / XAREA(:,:)
          XDIAG_WF    (:,:) = XDIAG_WF    (:,:) + XWFLOOD   (:,:)
          XDIAG_LF    (:,:) = XDIAG_LF    (:,:) + XFLOOD_LEN(:,:)
          XDIAG_HSF   (:,:) = XDIAG_HSF   (:,:) + ZHSF      (:,:)
          XDIAG_SOURCE(:,:) = XDIAG_SOURCE(:,:) + ZSOURCE   (:,:) &
                            * XTSTEP_COUPLING / XAREA(:,:)
    ENDWHERE
  ENDIF
!
! Coupling variables
!
  WHERE(XFFLOOD(:,:)>=0.01)
        XFFLOOD_C(:,:)=XFFLOOD(:,:)
        XHFLOOD_C(:,:)=XHFLOOD(:,:)
  ELSEWHERE
        XFFLOOD_C(:,:)=0.0
        XHFLOOD_C(:,:)=0.0
  ENDWHERE
!
ENDIF       
!
!-------------------------------------------------------------------------------
!Store result
!-------------------------------------------------------------------------------
!
IF(LPRINT_TRIP)WRITE(KLUOUT,*)''
!
CALL DIAG_TRIP_n(KLUOUT,KYEAR,KMONTH,KTRIP,PDURATION,     &
                 ZSURF_STO_OLD,ZQDIS_OLD,ZGROUND_STO_OLD, &
                 ZQGF_OLD,ZVEL_OLD,ZHS_OLD,ZFLOOD_STO_OLD,&
                 ZFF_OLD,ZHF_OLD,ZQFR_OLD,ZQRF_OLD,       &
                 ZVFIN_OLD,ZVFOUT_OLD,ZMEX_OLD,ZMDEF_OLD, &
                 ZWF_OLD,ZLF_OLD,ZHSF_OLD,ZQIN_OLD,       &
                 ZSOURCE_OLD                              )
!
!-------------------------------------------------------------------------------
!Write restart
!-------------------------------------------------------------------------------
!
IF(ORESTART.AND.KTRIP==INT(PDURATION/XTSTEP_COUPLING))THEN
   CALL RESTART_TRIP_n(KLUOUT)
ENDIF
!
!-------------------------------------------------------------------------------
! Deallocate local variables
!-------------------------------------------------------------------------------
!
DEALLOCATE(ZGOUT          )
DEALLOCATE(ZSOUT          )
DEALLOCATE(ZSIN           )
DEALLOCATE(ZSURF_STO_OLD  )
DEALLOCATE(ZQIN_OLD       )
DEALLOCATE(ZQDIS_OLD      )
DEALLOCATE(ZGROUND_STO_OLD)
DEALLOCATE(ZQGF_OLD       )
DEALLOCATE(ZVEL           )
DEALLOCATE(ZHS            )
DEALLOCATE(ZVEL_OLD       )
DEALLOCATE(ZHS_OLD        )
DEALLOCATE(ZSOURCE        )
DEALLOCATE(ZQFR           )
DEALLOCATE(ZQRF           )
DEALLOCATE(ZVFIN          )
DEALLOCATE(ZVFOUT         )
DEALLOCATE(ZMEX           )
DEALLOCATE(ZMDEF          )
DEALLOCATE(ZHSF           )
DEALLOCATE(ZFLOOD_STO_OLD )
DEALLOCATE(ZFF_OLD        )
DEALLOCATE(ZHF_OLD        )
DEALLOCATE(ZQFR_OLD       )
DEALLOCATE(ZQRF_OLD       )
DEALLOCATE(ZVFIN_OLD      )
DEALLOCATE(ZVFOUT_OLD     )
DEALLOCATE(ZMEX_OLD       )
DEALLOCATE(ZMDEF_OLD      )
DEALLOCATE(ZWF_OLD        )
DEALLOCATE(ZLF_OLD        )
DEALLOCATE(ZHSF_OLD       )
DEALLOCATE(ZSOURCE_OLD    )
!
!-------------------------------------------------------------------------------
!-------------------------------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('TRIP_INTERFACE',1,ZHOOK_HANDLE)
END SUBROUTINE TRIP_INTERFACE
