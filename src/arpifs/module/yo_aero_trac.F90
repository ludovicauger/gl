MODULE YO_AERO_TRAC
  
  ! *yo_aero_trac*  Contains parameters defining the physical and 
  !                 chemical properties of the m7 aerosol scheme.
  !
  ! Authors:
  ! --------
  !   based on *mo_aero_trac* and *HAM_request_tracer* by
  ! P. Stier (MPI)                                 2001/2002 
  ! E. Vignati and J. Wilson (JRC / EI)            2000

  ! JJMorcrette: 20100120 reorganized, rewritten and adapted to ECMWF IFS 
  !              as YO_AERO_TRAC initialized in SU_AERM7

USE PARKIND1  ,ONLY : JPIM

IMPLICIT NONE

SAVE

  !--- Module variables:
  !
  !    Tracer indices:
  !
  !    Legend: iABBCD
  !
  !            A:  m  = particle mass mixing ratio, n number mixing ratio
  !            BB: s4 = sulfate, bc/oc = black/organic carbon, du = dust, ss = seasalt
  !            C:  n  = nucleation , k = Aitken, a = accumulation, c = coarse mode
  !            D:  i  = insoluble,  s = soluble

!-- aerosol components: 
  INTEGER(KIND=JPIM) :: IDT_MS4NS  ! mass mixing ratio sulfate        nuclea. soluble
  INTEGER(KIND=JPIM) :: IDT_MS4KS  ! mass mixing ratio sulfate        aitken  soluble
  INTEGER(KIND=JPIM) :: IDT_MS4AS  ! mass mixing ratio sulfate        accum.  soluble
  INTEGER(KIND=JPIM) :: IDT_MS4CS  ! mass mixing ratio sulfate        coarse  soluble
  INTEGER(KIND=JPIM) :: IDT_MBCKI  ! mass mixing ratio black carbon   aitken  insoluble
  INTEGER(KIND=JPIM) :: IDT_MBCKS  ! mass mixing ratio black carbon   aitken  soluble
  INTEGER(KIND=JPIM) :: IDT_MBCAS  ! mass mixing ratio black carbon   accum.  soluble
  INTEGER(KIND=JPIM) :: IDT_MBCCS  ! mass mixing ratio black carbon   coarse  soluble
  INTEGER(KIND=JPIM) :: IDT_MOCKI  ! mass mixing ratio organic carbon aitken  insoluble
  INTEGER(KIND=JPIM) :: IDT_MOCKS  ! mass mixing ratio organic carbon aitken  soluble
  INTEGER(KIND=JPIM) :: IDT_MOCAS  ! mass mixing ratio organic carbon accum.  soluble
  INTEGER(KIND=JPIM) :: IDT_MOCCS  ! mass mixing ratio organic carbon coarse  soluble
  INTEGER(KIND=JPIM) :: IDT_MSSAS  ! mass mixing ratio seasalt        accum.  soluble
  INTEGER(KIND=JPIM) :: IDT_MSSCS  ! mass mixing ratio seasalt        coarse  soluble
  INTEGER(KIND=JPIM) :: IDT_MDUAI  ! mass mixing ratio dust           accum.  insoluble
  INTEGER(KIND=JPIM) :: IDT_MDUAS  ! mass mixing ratio dust           accum.  soluble
  INTEGER(KIND=JPIM) :: IDT_MDUCI  ! mass mixing ratio dust           coarse  insoluble
  INTEGER(KIND=JPIM) :: IDT_MDUCS  ! mass mixing ratio dust           coarse  soluble

!-- aerosol numbers in various modes
  INTEGER(KIND=JPIM) :: IDT_NNS    ! number mixing ratio              nuclea. soluble
  INTEGER(KIND=JPIM) :: IDT_NKI    ! number mixing ratio              aitken  insoluble
  INTEGER(KIND=JPIM) :: IDT_NKS    ! number mixing ratio              aitken  soluble
  INTEGER(KIND=JPIM) :: IDT_NAI    ! number mixing ratio              accum.  insoluble
  INTEGER(KIND=JPIM) :: IDT_NAS    ! number mixing ratio              accum.  soluble
  INTEGER(KIND=JPIM) :: IDT_NCI    ! number mixing ratio              coarse  insoluble
  INTEGER(KIND=JPIM) :: IDT_NCS    ! number mixing ratio              coarse  soluble

!-- precursors
  INTEGER(KIND=JPIM) :: IDT_DMS    ! mass mixing ratio dms
  INTEGER(KIND=JPIM) :: IDT_SO2    ! mass mixing ratio so2
  INTEGER(KIND=JPIM) :: IDT_SO4    ! mass mixing ratio so4

  INTEGER(KIND=JPIM) :: IDT_OH     ! mass mixing ratio oh    - currently prescribed offline
  INTEGER(KIND=JPIM) :: IDT_H2O2   ! mass mixing ratio h2o2  - currently prescribed offline
  INTEGER(KIND=JPIM) :: IDT_O3     ! mass mixing ratio o3    - currently prescribed offline
  INTEGER(KIND=JPIM) :: IDT_NO2    ! mass mixing ratio no2   - currently prescribed offline

!-- water vapour amounts relevant for modes of soluble aerosols
  INTEGER(KIND=JPIM) :: IDT_MWANS  ! mass mixing ratio aerosol water  nuclea. soluble
  INTEGER(KIND=JPIM) :: IDT_MWAKS  ! mass mixing ratio aerosol water  aitken  soluble
  INTEGER(KIND=JPIM) :: IDT_MWAAS  ! mass mixing ratio aerosol water  accum.  soluble
  INTEGER(KIND=JPIM) :: IDT_MWACS  ! mass mixing ratio aerosol water  coarse  soluble

!-- cloud particle
  INTEGER(KIND=JPIM) :: IDT_CDNC   ! cloud droplet number concentration
  INTEGER(KIND=JPIM) :: IDT_ICNC   ! ice   cristal number concentration

!     ------------------------------------------------------------------
END MODULE YO_AERO_TRAC
