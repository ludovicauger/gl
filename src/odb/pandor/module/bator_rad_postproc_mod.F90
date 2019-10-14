MODULE BATOR_RAD_POSTPROC_MOD

!**************************************************************************************************
! Source Filename  | bator_rad_postproc_mod.F90
! Author           | LF Meunier (CNRM/GMAP/OBS)
! Creation Date    | 14/10/2013
!--------------------------------------------------------------------------------------------------
! Description : Module dedicated to radiance postprocessing
!
!==================================================================================================
! PrintAvgMask
! ReadAvgMask
! FreeAvgMask
! SetupDataBundle
! FreeDataBundle
! AppendToDataBundle
! TransferDataBundle
! NaturalMergeSort
! RadSortHdr
! RadAvgBodies
! CalcSolarZenith
!--------------------------------------------------------------------------------------------------
! History :
!   LF Meunier    29-01-2015  V2 of averaging files (averaging can be performed on a rectangle)
!**************************************************************************************************

<<<<<<< HEAD
USE PARKIND1, ONLY            : JPIM, JPRB, JPIB, JPRD
=======
USE PARKIND1, ONLY            : JPIM, JPRD, JPIB
>>>>>>> mf-CY46T1_bf.02
USE YOMHOOK, ONLY             : LHOOK, DR_HOOK
USE BATOR_MODULE, ONLY        : BATOUT, ZENT, ZENTSUP, ZWAGON, CLSID, &
                              & NCIOCH, NCIDAT, NCIETM, NCINLV, NCILON, NCILAT, &
                              & RABSO, NABSI, ABOR1, NMxChan, NULOBI, RADIANS
USE BATOR_DATETIME_MOD, ONLY  : TDate, NewDate, DiffDate, ReturnDateArray
USE YOMCST, ONLY              : RPI

IMPLICIT NONE

TYPE AvgMaskDef
  ! Version of the mask file
  INTEGER(KIND=JPIM)          :: version
  ! Time difference between two scanlines
  REAL(KIND=JPRD)             :: ref_tdiff
  ! Averaging mask (and its size)
  ! Example : 1 1 1 0
  !           1 1 1 0
  !           1 1 1 0
  !           0 0 0 0
  ! This will average observation on a 4x4 grid but only 9 observations will be
  ! averages (The one flagged with 0 will be thrown away)
  INTEGER(KIND=JPIM), POINTER :: mask_values(:, :)
  INTEGER(KIND=JPIM)          :: size_mask_x
  INTEGER(KIND=JPIM)          :: size_mask_y
  ! Coordinate (inside the mask) of the original pixel that will contains the
  ! averaged observation
  INTEGER(KIND=JPIM)          :: center_x
  INTEGER(KIND=JPIM)          :: center_y
  ! Averaging method for a given channel (and number of channels)
  INTEGER(KIND=JPIM), POINTER :: avg_method(:, :)
  INTEGER(KIND=JPIM)          :: n_channels ! (computed)
  ! Number of pixels used for the averaging (computed)
  INTEGER(KIND=JPIM)          :: n_active
END TYPE

TYPE DataBundle
  ! Holds data that will eventually replace the current observation arrays
  REAL(KIND=JPRD), POINTER    :: ZENT(:,:), ZENTSUP(:,:), ZWAGON(:,:)
  CHARACTER(LEN=8), POINTER   :: CLSID(:)
  INTEGER(KIND=JPIM)          :: IOBS, IOBS_MAX
  INTEGER(KIND=JPIB)          :: IW, IW_MAX
END TYPE

CONTAINS

!=====================================================================

SUBROUTINE PrintAvgMask(MASK)
!**************************************************************************************************
! Subroutine/Function | PrintAvgMask
! Source Filename     | bator_rad_postproc_mod.F90
! Author              | LF. Meunier (CNRM/GMAP/OBS)
! Creation Date       | 14/10/2013
!--------------------------------------------------------------------------------------------------
! Description : Print informations about a given averaging mask
!--------------------------------------------------------------------------------------------------
! History :
!   LF Meunier    29-01-2015  V2 of averaging files
!**************************************************************************************************
  TYPE(AvgMaskDef), INTENT(IN)  :: MASK

  REAL(KIND=JPRD)               :: ZHOOK_HANDLE
  INTEGER(KIND=JPIM)            :: JITEM, JITEM2

  IF (LHOOK) CALL DR_HOOK('PrintAvgMask',0,ZHOOK_HANDLE)

  IF (MASK%ref_tdiff == RABSO) THEN
    WRITE(BATOUT, FMT='(A)') "Mask not found."
  ELSE
    WRITE(BATOUT, FMT='("FileVersion=",I2," MaskSize=",I3,"x",I3," MaskCenter=(",I3,",",I3,")")') &
      & MASK%version, MASK%size_mask_x, MASK%size_mask_y, MASK%center_x, MASK%center_y
    WRITE(BATOUT, FMT='("Ref Tdiff=",F8.4," Mask to be used: ")') MASK%ref_tdiff
    DO JITEM=1, MASK%size_mask_y
      DO JITEM2=1, MASK%size_mask_x
        WRITE(BATOUT, FMT='(I3)', ADVANCE='no') MASK%mask_values(JITEM2, JITEM)
      ENDDO
      WRITE(BATOUT, FMT='("")')
    ENDDO
    WRITE(BATOUT, FMT='("Averaging method: Channel#  Method")')
    DO JITEM=1, MASK%n_channels
      WRITE(BATOUT, FMT='("                  ",I8,I8)') &
        & MASK%avg_method(1, JITEM), MASK%avg_method(2, JITEM)
    END DO
    
  ENDIF 

  IF (LHOOK) CALL DR_HOOK('PrintAvgMask',1,ZHOOK_HANDLE)

END SUBROUTINE PrintAvgMask

!=====================================================================

FUNCTION ReadAvgMask(CDBASE)
!**************************************************************************************************
! Subroutine/Function | ReadAvgMask
! Source Filename     | bator_rad_postproc_mod.F90
! Author              | LF. Meunier (CNRM/GMAP/OBS)
! Creation Date       | 14/10/2013
!--------------------------------------------------------------------------------------------------
! Description : Read an averaging mask from file.
!   The input file should be named "mask.CDBASE".
!   The AvgMaskDef structure is return by the function
!--------------------------------------------------------------------------------------------------
! History :
!   LF Meunier    29-01-2015  V2 of averaging files (averaging can be performed on a rectangle)
!**************************************************************************************************
  CHARACTER(LEN=*), INTENT(IN)  :: CDBASE
  TYPE(AvgMaskDef)              :: ReadAvgMask
  
  REAL(KIND=JPRD)               :: ZHOOK_HANDLE
  CHARACTER(LEN=LEN(CDBASE)+6)  :: CLMASK_FILE
  CHARACTER(LEN=256)            :: CLTMP
  INTEGER(KIND=JPIM)            :: IOS, ICH, IAVG
  INTEGER(KIND=JPIM)            :: JX, JY
  LOGICAL                       :: LLFILEOK
  INTEGER(KIND=JPIM)            :: ITMPMTD(2, NMxChan)

  IF (LHOOK) CALL DR_HOOK('ReadAvgMask',0,ZHOOK_HANDLE)

  WRITE(BATOUT,'("       Reading the averaging maskfile...")')

  WRITE(CLMASK_FILE, FMT='("mask.",A)') CDBASE

  INQUIRE(FILE=TRIM(CLMASK_FILE), EXIST=LLFILEOK)

  IF (LLFILEOK) THEN

    OPEN(UNIT=NULOBI, FILE=TRIM(CLMASK_FILE), FORM="formatted", &
       & ACCESS="sequential", ACTION="read", POSITION="rewind",   &
       & IOSTAT=IOS )
    IF (IOS /= 0) CALL ABOR1("Impossible to open the mask file.")

    ! Attempt to read the version of the averaging file
    READ(UNIT=NULOBI, FMT='(A)') CLTMP
    IF (CLTMP(1:8) == 'VERSION ') THEN
      READ(CLTMP(9:), FMT='(I2)') ReadAvgMask%version
      READ(UNIT=NULOBI, FMT=* ) ReadAvgMask%ref_tdiff
    ELSE
      ReadAvgMask%version = 1 
      READ(CLTMP, FMT=* ) ReadAvgMask%ref_tdiff
    ENDIF

    READ(UNIT=NULOBI, FMT=* ) ReadAvgMask%center_x, ReadAvgMask%center_y
    IF (ReadAvgMask%version == 1) THEN
      READ(UNIT=NULOBI, FMT=* ) ReadAvgMask%size_mask_x
      ReadAvgMask%size_mask_y = ReadAvgMask%size_mask_x
    ELSE
      READ(UNIT=NULOBI, FMT=* ) ReadAvgMask%size_mask_x, ReadAvgMask%size_mask_y
    ENDIF

    IF (ReadAvgMask%size_mask_x > 0 .AND. ReadAvgMask%size_mask_y > 0) THEN
      ALLOCATE(ReadAvgMask%mask_values(ReadAvgMask%size_mask_x, &
                                     & ReadAvgMask%size_mask_y))
    ELSE
      CALL ABOR1("The mask size is not greater than 0")
    ENDIF
    READ(UNIT=NULOBI, FMT=* ) ReadAvgMask%mask_values

    READ(UNIT=NULOBI, FMT=*, IOSTAT=IOS) CLTMP
    ReadAvgMask%n_channels = 0
    DO WHILE (IOS == 0)
      READ(UNIT=NULOBI, FMT=*, IOSTAT=IOS) ICH, IAVG
      IF (IOS == 0) THEN
        ReadAvgMask%n_channels = ReadAvgMask%n_channels + 1
        ITMPMTD(:, ReadAvgMask%n_channels) = (/ ICH, IAVG /)
      ENDIF
    ENDDO
    CLOSE(NULOBI)
    IF (ReadAvgMask%n_channels > 0) THEN
      ALLOCATE(ReadAvgMask%avg_method(2, ReadAvgMask%n_channels))
    ELSE
      CALL ABOR1("The mask file should contain at least 1 channel specif.")
    ENDIF
    ReadAvgMask%avg_method(:, :) = ITMPMTD(:, 1:ReadAvgMask%n_channels)

    ReadAvgMask%n_active = 0
    DO JY=1, ReadAvgMask%size_mask_y
      DO JX=1, ReadAvgMask%size_mask_x
        IF (ReadAvgMask%mask_values(JX, JY) > 0) &
          & ReadAvgMask%n_active = ReadAvgMask%n_active + 1
      ENDDO
    ENDDO

  ELSE
    
    ReadAvgMask%ref_tdiff = RABSO
    NULLIFY(ReadAvgMask%mask_values)
    NULLIFY(ReadAvgMask%avg_method)

  ENDIF

  IF (LHOOK) CALL DR_HOOK('ReadAvgMask',1,ZHOOK_HANDLE)

END FUNCTION ReadAvgMask

!=====================================================================

SUBROUTINE FreeAvgMask(MASK)
!**************************************************************************************************
! Subroutine/Function | FreeAvgMask
! Source Filename     | bator_rad_postproc_mod.F90
! Author              | LF. Meunier (CNRM/GMAP/OBS)
! Creation Date       | 14/10/2013
!--------------------------------------------------------------------------------------------------
! Description : Deallocate things inside the AvgMaskDef structure
!--------------------------------------------------------------------------------------------------
! History :
!**************************************************************************************************
  TYPE(AvgMaskDef), INTENT(INOUT)  :: MASK

  REAL(KIND=JPRD)               :: ZHOOK_HANDLE

  IF (LHOOK) CALL DR_HOOK('FreeAvgMask',0,ZHOOK_HANDLE)

  IF (ASSOCIATED(MASK%mask_values)) DEALLOCATE(MASK%mask_values)
  IF (ASSOCIATED(MASK%avg_method)) DEALLOCATE(MASK%avg_method)

  IF (LHOOK) CALL DR_HOOK('FreeAvgMask',1,ZHOOK_HANDLE)

END SUBROUTINE FreeAvgMask

!=====================================================================

FUNCTION SetupDataBundle(KOBS_MAX, KW_MAX)
!**************************************************************************************************
! Subroutine/Function | SetupDataBundle
! Source Filename     | bator_rad_postproc_mod.F90
! Author              | LF. Meunier (CNRM/GMAP/OBS)
! Creation Date       | 14/10/2013
!--------------------------------------------------------------------------------------------------
! Description : Allocate things inside the DataBundle structure
!   KOBS_MAX stands for the maximum size of ZENT like arrays
!   KW_MAX   stands for the maximum size of the ZWAGON like arrays
!--------------------------------------------------------------------------------------------------
! History :
!**************************************************************************************************
  TYPE(DataBundle)                :: SetupDataBundle
  INTEGER(JPIM), INTENT(IN)       :: KOBS_MAX
  INTEGER(JPIB), INTENT(IN)       :: KW_MAX

  REAL(KIND=JPRD)               :: ZHOOK_HANDLE
  INTEGER(JPIM)                   :: IGSIZE

  IF (LHOOK) CALL DR_HOOK('SetupDataBundle',0,ZHOOK_HANDLE)

  SetupDataBundle%IOBS_MAX = KOBS_MAX
  SetupDataBundle%IW_MAX = KW_MAX

  SetupDataBundle%IOBS = 1
  SetupDataBundle%IW = 1

  IGSIZE = SIZE(ZENT, 2)
  ALLOCATE(SetupDataBundle%ZENT(KOBS_MAX, IGSIZE))
  IGSIZE = SIZE(ZENTSUP, 2)
  ALLOCATE(SetupDataBundle%ZENTSUP(KOBS_MAX, IGSIZE))
  IGSIZE = SIZE(ZWAGON, 2)
  ALLOCATE(SetupDataBundle%ZWAGON(KW_MAX, IGSIZE))
  ALLOCATE(SetupDataBundle%CLSID(KOBS_MAX))

  IF (LHOOK) CALL DR_HOOK('SetupDataBundle',1,ZHOOK_HANDLE)

END FUNCTION SetupDataBundle

!=====================================================================

SUBROUTINE FreeDataBundle(BUNDLE)
!**************************************************************************************************
! Subroutine/Function | FreeDataBundle
! Source Filename     | bator_rad_postproc_mod.F90
! Author              | LF. Meunier (CNRM/GMAP/OBS)
! Creation Date       | 14/10/2013
!--------------------------------------------------------------------------------------------------
! Description : Deallocate things inside the DataBundle structure
!--------------------------------------------------------------------------------------------------
! History :
!**************************************************************************************************
  TYPE(DataBundle), INTENT(INOUT) :: BUNDLE

  REAL(KIND=JPRD)                 :: ZHOOK_HANDLE

  IF (LHOOK) CALL DR_HOOK('FreeDataBundle',0,ZHOOK_HANDLE)

  IF (ASSOCIATED(BUNDLE%ZENT)) DEALLOCATE(BUNDLE%ZENT)
  IF (ASSOCIATED(BUNDLE%ZENTSUP)) DEALLOCATE(BUNDLE%ZENTSUP)
  IF (ASSOCIATED(BUNDLE%ZWAGON)) DEALLOCATE(BUNDLE%ZWAGON)
  IF (ASSOCIATED(BUNDLE%CLSID)) DEALLOCATE(BUNDLE%CLSID)

  IF (LHOOK) CALL DR_HOOK('FreeDataBundle',1,ZHOOK_HANDLE)

END SUBROUTINE FreeDataBundle

!=====================================================================

SUBROUTINE AppendToDataBundle(BUNDLE, KIN_IDX, KWAGON_IDX)
!**************************************************************************************************
! Subroutine/Function | AppendToDataBundle
! Source Filename     | bator_rad_postproc_mod.F90
! Author              | LF. Meunier (CNRM/GMAP/OBS)
! Creation Date       | 14/10/2013
!--------------------------------------------------------------------------------------------------
! Description : Add a new observation inside a DataBundle structure
!   BUNDLE    : Structure where the observation is added
!   KIN_IDX   : Index of the observation in ZENT, ZENTSUP, etc. where the
!               observation is taken
!   KWAGON_IDX: Array that contains the mapping between ZENT like arrays and the
!               KWAGON array (i.e. location of the first body for a given header)
!   If the maximum size specified in SetupDataBundle is exceeded, a call to
!   ABOR1 is thrown
!--------------------------------------------------------------------------------------------------
! History :
!**************************************************************************************************
  TYPE(DataBundle), INTENT(INOUT)   :: BUNDLE
  INTEGER(KIND=JPIM), INTENT(IN)    :: KIN_IDX
  INTEGER(KIND=JPIB), INTENT(IN)    :: KWAGON_IDX(:)

  REAL(KIND=JPRD)                   :: ZHOOK_HANDLE
  INTEGER(KIND=JPIM)                :: INLV

  IF (LHOOK) CALL DR_HOOK('AppendToDataBundle',0,ZHOOK_HANDLE)

  INLV =  ZENT(KIN_IDX, NCINLV)
  IF (BUNDLE%IOBS > BUNDLE%IOBS_MAX) &
    & CALL ABOR1('Temporary array size exceeded: IOBS_MAX')
  IF (BUNDLE%IW + INLV - 1 > BUNDLE%IW_MAX) &
    & CALL ABOR1('Temporary array size exceeded: IW_MAX')

  BUNDLE%ZENT(BUNDLE%IOBS, :) = ZENT(KIN_IDX, :)
  BUNDLE%ZENTSUP(BUNDLE%IOBS, :) = ZENTSUP(KIN_IDX, :)
  BUNDLE%CLSID(BUNDLE%IOBS) = CLSID(KIN_IDX)
  BUNDLE%ZWAGON(BUNDLE%IW:(BUNDLE%IW + INLV - 1), :) = &
    & ZWAGON(KWAGON_IDX(KIN_IDX):(KWAGON_IDX(KIN_IDX) + INLV - 1), :)

  BUNDLE%IW = BUNDLE%IW + INLV
  BUNDLE%IOBS = BUNDLE%IOBS + 1

  IF (LHOOK) CALL DR_HOOK('AppendToDataBundle',1,ZHOOK_HANDLE)
  
END SUBROUTINE AppendToDataBundle

!=====================================================================

SUBROUTINE TransferDataBundle(BUNDLE, KPREVOBS, KPREVW, KOBS, KW)
!**************************************************************************************************
! Subroutine/Function | TransferDataBundle
! Source Filename     | bator_rad_postproc_mod.F90
! Author              | LF. Meunier (CNRM/GMAP/OBS)
! Creation Date       | 14/10/2013
!--------------------------------------------------------------------------------------------------
! Description : Copy the data of a DataBundle structure inside Bator's global
!               arrays
!   BUNDLE    : Structure from which data are taken
!   KPREVOBS  : New number of headers already processed
!   KPREVW    : New number of bodies already processed
!   KOBS      : New number of headers
!   KW        : New number of bodies
!--------------------------------------------------------------------------------------------------
! History :
!   LF Meunier    30-01-2015  Do not overwrite data that where already processed (KPREVOBS and KPREVW)
!**************************************************************************************************
  TYPE(DataBundle), INTENT(INOUT)   :: BUNDLE
  INTEGER(KIND=JPIM), INTENT(IN)    :: KPREVOBS
  INTEGER(KIND=JPIB), INTENT(IN)    :: KPREVW
  INTEGER(KIND=JPIM), INTENT(INOUT) :: KOBS
  INTEGER(KIND=JPIB), INTENT(INOUT) :: KW

  REAL(KIND=JPRD)                   :: ZHOOK_HANDLE

  IF (LHOOK) CALL DR_HOOK('TransferDataBundle',0,ZHOOK_HANDLE)

  KOBS = KPREVOBS + BUNDLE%IOBS - 1
  KW = KPREVW + BUNDLE%IW - 1
  ZENT(KPREVOBS + 1:KOBS, :) = BUNDLE%ZENT(1:BUNDLE%IOBS - 1, :)
  ZENTSUP(KPREVOBS + 1:KOBS, :) = BUNDLE%ZENTSUP(1:BUNDLE%IOBS - 1, :)
  CLSID(KPREVOBS + 1:KOBS) = BUNDLE%CLSID(1:BUNDLE%IOBS - 1)
  ZWAGON(KPREVW +1:KW, :) = BUNDLE%ZWAGON(1:BUNDLE%IW - 1, :)

  CALL FreeDataBundle(BUNDLE)

  IF (LHOOK) CALL DR_HOOK('TransferDataBundle',1,ZHOOK_HANDLE)

END SUBROUTINE TransferDataBundle

!=====================================================================

FUNCTION NaturalMergeSort(KOBS, KHDRVECTOR)
!**************************************************************************************************
! Subroutine/Function | NaturalMergeSort
! Source Filename     | bator_rad_postproc_mod.F90
! Author              | LF. Meunier (CNRM/GMAP/OBS)
! Creation Date       | 14/10/2013
!--------------------------------------------------------------------------------------------------
! Description : Sort the KHDRVECTOR array in increasing order
!   KOBS  : Size of the second dimension of the KHDRVECTOR vector
!   This function returns True if there was a need to sort the array or False if
!   the array was already sorted.
!
!   The first dimension of the KHDRVECTOR must be > 1.
!   Let's say that :
!     KHDRVECTOR(:,1) = (/ 1, 254, 20131101, 58 /)
!     KHDRVECTOR(:,2) = (/ 2, 254, 20131101, 60 /)
!     KHDRVECTOR(:,3) = (/ 3, 254, 20131105,  1 /)
!     KHDRVECTOR(:,4) = (/ 4, 201, 20131106,  1 /)
!     KHDRVECTOR(:,5) = (/ 5, 201, 20131106,  2 /)
!   We have the following order relation (one can see that the value in the
!   first column is ignored):
!     KHDRVECTOR(:,1) < KHDRVECTOR(:,2)
!     KHDRVECTOR(:,2) < KHDRVECTOR(:,3)
!     KHDRVECTOR(:,3) > KHDRVECTOR(:,4)
!     KHDRVECTOR(:,1) > KHDRVECTOR(:,4)
!  The KHDRVECTOR will sorted according to this order relation. At the end:
!     KHDRVECTOR(:,1) = (/ 4, 201, 20131106,  1 /)
!     KHDRVECTOR(:,2) = (/ 5, 201, 20131106,  2 /)
!     KHDRVECTOR(:,3) = (/ 1, 254, 20131101, 58 /)
!     KHDRVECTOR(:,4) = (/ 2, 254, 20131101, 60 /)
!     KHDRVECTOR(:,5) = (/ 3, 254, 20131105,  1 /)
!
!   A natural merge sort algorithm is used (see wikipedia). It exploits the fact
!   that the input array might be already partially sorted.
! 
!--------------------------------------------------------------------------------------------------
! History :
!**************************************************************************************************
  LOGICAL                                         :: NaturalMergeSort
  INTEGER(KIND=JPIM), INTENT(IN)                  :: KOBS
  INTEGER(KIND=JPIM), POINTER, INTENT(INOUT)      :: KHDRVECTOR(:,:)

  REAL(KIND=JPRD)                                 :: ZHOOK_HANDLE
  INTEGER(KIND=JPIM), POINTER                     :: IWINDOWS_IDX(:)
  INTEGER(KIND=JPIM), POINTER                     :: IHDRTMP(:,:)
  INTEGER(KIND=JPIM)                              :: IWINDOWS_N
  INTEGER(KIND=JPIM)                              :: JITER, JWIN, JHDR

  IF (LHOOK) CALL DR_HOOK('RadNaturalMergeSort',0,ZHOOK_HANDLE)

  ! Array that contains the indexes of already sorted blocks of data
  ! Worst case: None of the entries are already in the proper order
  ALLOCATE(IWINDOWS_IDX(KOBS+1))

  ! Find if some elements are already sorted (i.e. initialize IWINDOWS_IDX)
  CALL NaturalMergeSortSetup(KOBS, KHDRVECTOR, IWINDOWS_IDX, IWINDOWS_N)

  ! Temp array used in the Bottom-Up merge
  ALLOCATE(IHDRTMP(SIZE(KHDRVECTOR,1),KOBS))

  ! Start Bottom-Up Merge iterations
  JITER = 0
  DO WHILE (IWINDOWS_N > 1)
    JITER = JITER + 1
    DO JWIN=1, IWINDOWS_N - 1, 2
      ! Merge
      CALL BottomUpMerge(KHDRVECTOR,IHDRTMP,IWINDOWS_IDX(JWIN), &
                       & IWINDOWS_IDX(JWIN+1), IWINDOWS_IDX(JWIN+2) - 1)
      ! Windows array update...
      IWINDOWS_IDX(((JWIN + 1) / 2) + 1) = IWINDOWS_IDX(JWIN+2)
    ENDDO
    ! Update the windows count
    IWINDOWS_N = (IWINDOWS_N - MODULO(IWINDOWS_N, 2)) / 2 + &
                & MODULO(IWINDOWS_N, 2)
    ! Don't forget the last element
    IWINDOWS_IDX(IWINDOWS_N + 1) = KOBS + 1
  ENDDO

  WRITE(BATOUT, FMT='("NaturalMergeSort: Done after ",I10," iterations")') &
      & JITER

  NaturalMergeSort = JITER > 0

  ! Free the temp and windows arrays
  DEALLOCATE(IHDRTMP)
  DEALLOCATE(IWINDOWS_IDX)

  IF (LHOOK) CALL DR_HOOK('RadNaturalMergeSort',1,ZHOOK_HANDLE)

  CONTAINS

    ! Order relation
    FUNCTION SortLeCompare(KLEN, A, B)
      INTEGER(KIND=JPIM), INTENT(IN)  :: KLEN
      INTEGER(KIND=JPIM), INTENT(IN)  :: A(KLEN), B(KLEN)
      LOGICAL                         :: SortLeCompare
      
      INTEGER(KIND=JPIM)              :: JELT
      LOGICAL                         :: LLGT, LLLT

      ! Check if A > B or A < B
      LLGT = .FALSE.
      LLLT = .FALSE.
      JELT = 2
      DO WHILE ((.NOT. LLGT) .AND. (.NOT. LLLT) .AND.(JELT <= KLEN))
        LLGT = LLGT .OR. (A(JELT) > B(JELT))
        LLLT = LLLT .OR. (A(JELT) < B(JELT))
        JELT = JELT + 1
      ENDDO
      ! A <= B ?
      SortLeCompare = LLLT .OR. ((.NOT. LLGT) .AND. (A(KLEN) == B(KLEN)))

    END FUNCTION SortLeCompare

    ! Find blocks of data that are already sorted
    SUBROUTINE NaturalMergeSortSetup(KOBS, KHDRVECTOR, WINDOWS_IDX, WINDOWS_N)
      INTEGER(KIND=JPIM), INTENT(IN)                  :: KOBS
      INTEGER(KIND=JPIM), POINTER, INTENT(INOUT)      :: KHDRVECTOR(:,:)
      INTEGER(KIND=JPIM), POINTER, INTENT(INOUT)      :: WINDOWS_IDX(:)
      INTEGER(KIND=JPIM), INTENT(OUT)                 :: WINDOWS_N

      REAL(KIND=JPRD)                                 :: ZHOOK_HANDLE
      INTEGER(KIND=JPIM)                              :: JHDR, ILEN

      IF (LHOOK) CALL DR_HOOK('RadNaturalMergeSortSetup',0,ZHOOK_HANDLE)

      WRITE(BATOUT, FMT='("NaturalMergeSort: ",I10," headers to process")') &
          & KOBS

      ILEN = SIZE(KHDRVECTOR,1)
      WINDOWS_N = 1
      WINDOWS_IDX(WINDOWS_N) = 1
      DO JHDR=1, KOBS - 1
        IF (.NOT.SortLeCompare(ILEN, KHDRVECTOR(:,JHDR), KHDRVECTOR(:,JHDR+1))) THEN
          WINDOWS_N = WINDOWS_N + 1
          WINDOWS_IDX(WINDOWS_N) = JHDR + 1
        ENDIF
      ENDDO
      WINDOWS_IDX(WINDOWS_N + 1) = KOBS + 1

      WRITE(BATOUT, FMT='("NaturalMergeSort: ",I10," window(s) found at the begining")') &
          & WINDOWS_N

      IF (LHOOK) CALL DR_HOOK('RadNaturalMergeSortSetup',1,ZHOOK_HANDLE)

    END SUBROUTINE NaturalMergeSortSetup
    
    ! Let's say we have two blocks of already sorted data (the first goes from
    ! index K0 -> KMOD - 1 and the second one from index KMID -> KEND). This
    ! routine will merge the two blocks so that at the end indexes K0 -> KEND
    ! are sorted.
    SUBROUTINE BottomUpMerge(KHDRVECTOR, KHDRTEMP, K0, KMID, KEND)
      INTEGER(KIND=JPIM), POINTER, INTENT(INOUT)      :: KHDRVECTOR(:,:)
      INTEGER(KIND=JPIM), POINTER, INTENT(INOUT)      :: KHDRTEMP(:,:)
      INTEGER(KIND=JPIM), INTENT(IN)                  :: K0, KMID, KEND

      REAL(KIND=JPRD)                                 :: ZHOOK_HANDLE
      INTEGER(KIND=JPIM)                              :: JELT, J0, J1, ILEN

      IF (LHOOK) CALL DR_HOOK('RadBottomUpMerge',0,ZHOOK_HANDLE)

      ILEN = SIZE(KHDRVECTOR,1)
      J0 = K0
      J1 = KMID

      DO JELT=K0, KEND
        IF ((J0 < KMID) .AND. (J1 > KEND &
          & .OR. SortLeCompare(ILEN, KHDRVECTOR(:,J0), KHDRVECTOR(:,J1)))) THEN
          KHDRTEMP(:, JELT) = KHDRVECTOR(:, J0)
          J0 = J0 + 1
        ELSE
          KHDRTEMP(:, JELT) = KHDRVECTOR(:, J1)
          J1 = J1 + 1
        ENDIF
      ENDDO
      ! Copy back the sorted array chunk
      KHDRVECTOR(:, K0:KEND) = KHDRTEMP(:, K0:KEND)

      IF (LHOOK) CALL DR_HOOK('RadBottomUpMerge',1,ZHOOK_HANDLE)

    END SUBROUTINE BottomUpMerge

END FUNCTION NaturalMergeSort

!=====================================================================

SUBROUTINE RadSortHdr(KPREVOBS, KPREVW, KOBS, KW, KSCANLINEIDX, KSCANPOSIDX)
!**************************************************************************************************
! Subroutine/Function | RadSortHdr
! Source Filename     | bator_rad_postproc_mod.F90
! Author              | LF. Meunier (CNRM/GMAP/OBS)
! Creation Date       | 14/10/2013
!--------------------------------------------------------------------------------------------------
! Description : Sort radiance observation in increasing order.
!   KPREVOBS, KPREVW  : Numberumber of observations, bodies already processed
!   KOBS, KW          : Number of observations, bodies
!   KSCANLINEIDX      : Index of the scanline in the ZENTSUP array
!   KSCANPOSIDX       : Index of the scan position in the ZENTSUP array
!
!   The order is defined according to the increasing values of :
!     SatID -> GenCentre/Subcentre -> Date -> Time -> Scanline -> Scan position
!
!--------------------------------------------------------------------------------------------------
! History :
!   LF Meunier    30-01-2015  Do not sort data that where already processed (KPREVOBS and KPREVW)
!   LF Meunier    30-01-2015  Use scanline number when sorting radiances
!**************************************************************************************************
  INTEGER(KIND=JPIM), INTENT(IN)                  :: KPREVOBS
  INTEGER(KIND=JPIB), INTENT(IN)                  :: KPREVW
  INTEGER(KIND=JPIM), INTENT(INOUT)               :: KOBS
  INTEGER(KIND=JPIB), INTENT(INOUT)               :: KW
  INTEGER(KIND=JPIM), INTENT(IN)                  :: KSCANLINEIDX, KSCANPOSIDX

  REAL(KIND=JPRD)                                 :: ZHOOK_HANDLE
  INTEGER(KIND=JPIM), POINTER                     :: IHDRVECTOR(:,:)
  INTEGER(KIND=JPIM)                              :: JHDR, JKW, JNEW
  INTEGER(KIND=JPIM)                              :: INEWOBS, ISAT, IOLD_IDX, IWAGON_LEN
  INTEGER(KIND=JPIB), ALLOCATABLE                 :: IWAGON_IDX(:)
  REAL(KIND=JPRD), ALLOCATABLE                    :: ZENT_TMP(:,:)
  REAL(KIND=JPRD), ALLOCATABLE                    :: ZENTSUP_TMP(:,:)
  REAL(KIND=JPRD), ALLOCATABLE                    :: ZWAGON_TMP(:,:)
  CHARACTER(LEN=8), ALLOCATABLE                   :: CLSID_TMP(:)

  IF (LHOOK) CALL DR_HOOK('RadSortHdr',0,ZHOOK_HANDLE)

  INEWOBS = KOBS - KPREVOBS

  IF (INEWOBS > 1) THEN

    ! Create and fill the vector that will be sorted
    ALLOCATE(IHDRVECTOR(7, INEWOBS))
    DO JNEW=1, INEWOBS
      JHDR = JNEW + KPREVOBS
      READ(CLSID(JHDR), '(I8)') ISAT
      IHDRVECTOR(1, JNEW) = JNEW
      IHDRVECTOR(2, JNEW) = ISAT
      IHDRVECTOR(3, JNEW) = INT(ZENT(JHDR, NCIOCH))
      IHDRVECTOR(4, JNEW) = INT(ZENT(JHDR, NCIDAT))
      IHDRVECTOR(5, JNEW) = INT(ZENT(JHDR, NCIETM))
      IHDRVECTOR(6, JNEW) = INT(ZENTSUP(JHDR, KSCANLINEIDX))
      IHDRVECTOR(7, JNEW) = INT(ZENTSUP(JHDR, KSCANPOSIDX))
    ENDDO

    ! Sort the vector and swapp arrays only if needed
    IF (NaturalMergeSort(INEWOBS, IHDRVECTOR)) THEN

      ! Index ZWAGON
      ALLOCATE(IWAGON_IDX(INEWOBS + 1))
      IWAGON_IDX(1) = 1
      DO JNEW=1, INEWOBS
        IWAGON_IDX(JNEW + 1) = IWAGON_IDX(JNEW) + INT(ZENT(JNEW + KPREVOBS,NCINLV))
      ENDDO
      
      ! swap array... ZENT
      ALLOCATE(ZENT_TMP(INEWOBS, SIZE(ZENT, 2)))
      ZENT_TMP(:,:) = ZENT(KPREVOBS + 1:KOBS,:)
      DO JNEW=1, INEWOBS
        ZENT(JNEW + KPREVOBS, :) = ZENT_TMP(IHDRVECTOR(1, JNEW), :)
      ENDDO
      DEALLOCATE(ZENT_TMP)
      ! swap array... ZENTSUP
      ALLOCATE(ZENTSUP_TMP(INEWOBS, SIZE(ZENTSUP, 2)))
      ZENTSUP_TMP(:,:) = ZENTSUP(KPREVOBS + 1:KOBS,:)
      DO JNEW=1, INEWOBS
        ZENTSUP(JNEW + KPREVOBS, :) = ZENTSUP_TMP(IHDRVECTOR(1, JNEW), :)
      ENDDO
      DEALLOCATE(ZENTSUP_TMP)
      ! swap array... CLSID
      ALLOCATE(CLSID_TMP(INEWOBS))
      CLSID_TMP(:) = CLSID(KPREVOBS + 1:KOBS)
      DO JNEW=1, INEWOBS
        CLSID(JNEW + KPREVOBS) = CLSID_TMP(IHDRVECTOR(1, JNEW))
      ENDDO
      DEALLOCATE(CLSID_TMP)
      ! swap array... ZWAGON
      ALLOCATE(ZWAGON_TMP(KW - KPREVW, SIZE(ZWAGON, 2)))
      ZWAGON_TMP(:,:) = ZWAGON(KPREVW + 1:KW, :)
      JKW = KPREVW + 1
      DO JNEW=1, INEWOBS
        IOLD_IDX = IHDRVECTOR(1, JNEW)
        IWAGON_LEN = IWAGON_IDX(IOLD_IDX+1) - IWAGON_IDX(IOLD_IDX)
        ZWAGON(JKW:(JKW + IWAGON_LEN - 1), :) =  ZWAGON_TMP(IWAGON_IDX(IOLD_IDX): &
                                                          & IWAGON_IDX(IOLD_IDX+1)-1, :)
        JKW = JKW + IWAGON_LEN
      ENDDO
      DEALLOCATE(ZWAGON_TMP)

      DEALLOCATE(IWAGON_IDX)

    ENDIF

    ! Not needed anymore
    DEALLOCATE(IHDRVECTOR)

  ELSE

    WRITE(BATOUT, FMT='("RadSortHdr: kobs=",I1,". There is nothing to do !")') &
        & KOBS

  ENDIF

  IF (LHOOK) CALL DR_HOOK('RadSortHdr',1,ZHOOK_HANDLE)
  
END SUBROUTINE RadSortHdr

!=====================================================================

SUBROUTINE RadAvgBodies(KPREVOBS, KPREVW, KOBS, KW, AVGDEF, KSCANLINEIDX, KSCANPOSIDX, &
                      & KSATZENIDX, KSATAZIIDX, KCHIDX, KTBIDX, KSTDEVIDX, KNAVGIDX)
!**************************************************************************************************
! Subroutine/Function | RadSortHdr
! Source Filename     | bator_rad_postproc_mod.F90
! Author              | LF. Meunier (CNRM/GMAP/OBS)
! Creation Date       | 14/10/2013
!--------------------------------------------------------------------------------------------------
! Description : Average radiance observations according to a given averaging mask
!   KPREVOBS, KPREVW  : Number of observations, bodies already processed
!   KOBS, KW          : Number of observations, bodies
!   AVGDEF            : Averaging mask
!   KSCANLINEIDX      : Index of the scanline in the ZENTSUP array
!   KSCANPOSIDX       : Index of the scan position in the ZENTSUP array
!   KSATZENIDX        : Index of the sat zenith angle in the ZENTSUP array
!   KSATAZIIDX        : Index of the sat azimuth angle in the ZENTSUP array
!   KCHIDX            : Index of the channel number in the ZWAGON array
!   KTBIDX            : Index of the brightness temp in the ZWAGON array
!   KSTDEVIDX         : Index where the observation standard deviation will be
!                       outputed in ZWAGON array
!   KNAVGIDX          : Index where the number of averaged raw observations will be
!                       outputed in ZWAGON array
!
!   For now, only the aveging method n°1 is available
!
!--------------------------------------------------------------------------------------------------
! History :
!   LF Meunier    29-01-2015  V2 of averaging files (averaging can be performed on a rectangle)
!   LF Meunier    30-01-2015  Use of kprevobs and kprevw
!   LF Meunier    30-01-2015  Fast EPOCH time calculation
!**************************************************************************************************
  INTEGER(KIND=JPIM), INTENT(IN)        :: KPREVOBS
  INTEGER(KIND=JPIB), INTENT(IN)        :: KPREVW
  INTEGER(KIND=JPIM), INTENT(INOUT)     :: KOBS 
  INTEGER(KIND=JPIB), INTENT(INOUT)     :: KW
  TYPE(AvgMaskDef), INTENT(IN)          :: AVGDEF
  INTEGER(KIND=JPIM), INTENT(IN)        :: KSCANLINEIDX, KSCANPOSIDX, KSATZENIDX, KSATAZIIDX
  INTEGER(KIND=JPIM), INTENT(IN)        :: KCHIDX, KTBIDX, KSTDEVIDX, KNAVGIDX

  REAL(KIND=JPRD)                       :: ZHOOK_HANDLE
  INTEGER(KIND=JPIM)                    :: JHDR, JNEW, JX, JY, IMAPLINE
  INTEGER(KIND=JPIM)                    :: IMIN_SCAN, IMAX_SCAN, INEWOBS
  INTEGER(KIND=JPIB)                    :: IDATE, IPREDDATE
  INTEGER(KIND=JPIM), ALLOCATABLE       :: IMAP(:,:)
  INTEGER(KIND=JPIM)                    :: IPREDSAT, IPREDGEN, IPREDSCAN, ISAT
  INTEGER(KIND=JPIB), ALLOCATABLE       :: IWAGON_IDX(:), IDATE_TS(:)
  REAL(KIND=JPRD)                       :: ZTDIFF
  LOGICAL                               :: LLRESET
  TYPE(DataBundle)                      :: OUTDATA

  IF (LHOOK) CALL DR_HOOK('RadAvgBodies',0,ZHOOK_HANDLE)

  INEWOBS = KOBS - KPREVOBS
  WRITE(batout,'("       Obs averaging is starting... ",I0," headers ",I0," bodies.")') &
    & INEWOBS, KW - KPREVW

  ! Just in case there is nothing to do...
  IF (INEWOBS > 0) THEN

    ! Sort all the observations
    CALL RadSortHdr(KPREVOBS, KPREVW, KOBS, KW, KSCANLINEIDX, KSCANPOSIDX)

    ! Scanpos limits
    IMIN_SCAN = MINVAL(ZENTSUP(KPREVOBS + 1:KOBS, KSCANPOSIDX))
    IMAX_SCAN = MAXVAL(ZENTSUP(KPREVOBS + 1:KOBS, KSCANPOSIDX))

    ! Allocate temporary mapping array
    ALLOCATE(IMAP(CEILING(FLOAT(IMAX_SCAN - IMIN_SCAN + 1) / AVGDEF%size_mask_x) * &
                & AVGDEF%size_mask_x, AVGDEF%size_mask_y))

    ! Allocate averaged data container
    OUTDATA = SetupDataBundle(INT(INEWOBS / AVGDEF%n_active + 1), &
                            & INT(INEWOBS / AVGDEF%n_active + 1) * &
                            & INT(AVGDEF%n_channels, JPIB))

    ! Index ZWAGON
    ALLOCATE(IWAGON_IDX(KOBS + 1))
    IWAGON_IDX(1) = 1
    DO JHDR=1, KOBS
      IWAGON_IDX(JHDR + 1) = IWAGON_IDX(JHDR) + INT(ZENT(JHDR,NCINLV))
    ENDDO

    ! Date/Time to timestamp
    ALLOCATE(IDATE_TS(INEWOBS))
    IDATE_TS = FAST_DATE_TIMESTAMP(ZENT(KPREVOBS + 1:KOBS, NCIDAT), &
                                 & ZENT(KPREVOBS + 1:KOBS, NCIETM))

    LLRESET=.TRUE.
    JHDR = KPREVOBS + 1 
    ! Map all observations on a grid
    DO WHILE (JHDR <= KOBS)

      ! Sat ID
      READ(CLSID(JHDR), '(I8)') ISAT

      ! Give a more usable date and time...
      IDATE = IDATE_TS(JHDR - KPREVOBS)

      ! Fresh start...
      IF (LLRESET) THEN
        IPREDSAT = ISAT
        IPREDGEN = INT(ZENT(JHDR, NCIOCH))
        IPREDDATE =IDATE
        IPREDSCAN = INT(ZENTSUP(JHDR, KSCANPOSIDX))
        IMAPLINE = 1
        IMAP(:, :) = NABSI
        LLRESET = .FALSE.
      ENDIF

      ! Detect scanline changes
      IF (IPREDSAT == ISAT .AND. IPREDGEN == INT(ZENT(JHDR, NCIOCH))) THEN
        ZTDIFF = FLOAT(IDATE - IPREDDATE)
        IF (INT(ZENTSUP(JHDR, KSCANPOSIDX)) < IPREDSCAN .OR. &
          & ZTDIFF > AVGDEF%ref_tdiff) THEN
          ! If we are here, there has been a scanline change...
          IMAPLINE = IMAPLINE + MAX(1,NINT(ZTDIFF/AVGDEF%ref_tdiff))
          IPREDDATE = IDATE
          IF (IMAPLINE > AVGDEF%size_mask_y) THEN
            ! If we are here, the mapping array is full, we need to process it !
            LLRESET = .TRUE.
          ENDIF
        ENDIF
      ELSE
        ! If we are here, the SatID or gencentre/subcentre has changed...
        LLRESET = .TRUE.
      ENDIF

      IF (LLRESET) THEN
        ! Average data
        CALL AVERAGE_ELEMENTS(AVGDEF, IMAP, OUTDATA, IWAGON_IDX, &
                            & KSCANPOSIDX, KSATZENIDX, KSATAZIIDX, &
                            & KCHIDX, KTBIDX, KSTDEVIDX, KNAVGIDX)
      ELSE
        ! Accumulate header locations indexes for the next averaging...
        IPREDSCAN = INT(ZENTSUP(JHDR, KSCANPOSIDX))
        IMAP(IPREDSCAN - IMIN_SCAN + 1, IMAPLINE) = JHDR
        JHDR = JHDR + 1
      ENDIF

    ENDDO

    ! Also average the remaining scanlines
    CALL AVERAGE_ELEMENTS(AVGDEF, IMAP, OUTDATA, IWAGON_IDX, &
                        & KSCANPOSIDX, KSATZENIDX, KSATAZIIDX, &
                        & KCHIDX, KTBIDX, KSTDEVIDX, KNAVGIDX)

    DEALLOCATE(IMAP)
    DEALLOCATE(IWAGON_IDX)
    DEALLOCATE(IDATE_TS)

    ! Copy the new data in bator global arrays
    CALL TransferDataBundle(OUTDATA, KPREVOBS, KPREVW, KOBS, KW)

  ENDIF

  WRITE(batout,'("       Obs averaging is done...     ",I0," headers ",I0," bodies.")') &
    & KOBS - KPREVOBS, KW - KPREVW

  IF (LHOOK) CALL DR_HOOK('RadAvgBodies',1,ZHOOK_HANDLE)

  CONTAINS

    FUNCTION FAST_DATE_TIMESTAMP(KDATE, KTIME)
      ! Calculate the EPOCH time (seconds since 01/01/1970)
      REAL(KIND=JPRD), INTENT(IN) :: KDATE(:)
      REAL(KIND=JPRD), INTENT(IN) :: KTIME(:)
      INTEGER(KIND=JPIB)          :: FAST_DATE_TIMESTAMP(SIZE(KDATE))

      INTEGER(KIND=JPIM)          :: JHDR
      INTEGER(KIND=JPIM)          :: IYY, IMM, IDD, IHH, IMI, ISS, IA, IY, IM, IJD
      REAL(KIND=JPRD)             :: ZHOOK_HANDLE

      IF (LHOOK) CALL DR_HOOK('RadAvgBodies:FAST_DATE_TIMESTAMP',0,ZHOOK_HANDLE)

      DO JHDR=1, SIZE(KDATE)
        IYY = INT(KDATE(JHDR)) / 10000
        IMM = MOD(INT(KDATE(JHDR)) / 100, 100)
        IDD = MOD(INT(KDATE(JHDR)), 100)
        IHH = INT(KTIME(JHDR)) / 10000
        IMI = MOD(INT(KTIME(JHDR)) / 100, 100)
        ISS = MOD(INT(KTIME(JHDR)), 100)
        IA = (14 - IMM) / 12
        IY = IYY + 4800 - IA
        IM = IMM + 12 * IA - 3
        IJD = IDD + (153 * IM + 2) / 5 + &
            & 365 * IY + IY / 4 - IY / 100 + IY / 400 - 32045
        FAST_DATE_TIMESTAMP(JHDR) = (IJD - 2440588) * 86400 + &
                                  & IHH * 3600 + IMI * 60 + ISS
      ENDDO

      IF (LHOOK) CALL DR_HOOK('RadAvgBodies:FAST_DATE_TIMESTAMP',1,ZHOOK_HANDLE)

    END FUNCTION FAST_DATE_TIMESTAMP
 
    SUBROUTINE AVERAGE_ELEMENTS(AVGDEF, KMAP, OUTDATA, KWAGON_IDX, &
                              & KSCANPOSIDX, KSATZENIDX, KSATAZIIDX, &
                              & KCHIDX, KTBIDX, KSTDEVIDX, KNAVGIDX)
      TYPE(AvgMaskDef), INTENT(IN)    :: AVGDEF
      INTEGER(KIND=JPIM), INTENT(IN)  :: KMAP(:,:)
      TYPE(DataBundle), INTENT(INOUT) :: OUTDATA
      INTEGER(KIND=JPIB), INTENT(IN)  :: KWAGON_IDX(:)
      INTEGER(KIND=JPIM), INTENT(IN)  :: KSCANPOSIDX, KSATZENIDX, KSATAZIIDX
      INTEGER(KIND=JPIM), INTENT(IN)  :: KCHIDX, KTBIDX, KSTDEVIDX, KNAVGIDX

      REAL(KIND=JPRD)                 :: ZNEWVALUE(AVGDEF%n_channels)
      REAL(KIND=JPRD)                 :: ZNEWVALUE2(AVGDEF%n_channels)
      REAL(KIND=JPRD)                 :: ZNEWZEN, ZNEWAZI, ZNEWSCAN
      REAL(KIND=JPRD)                 :: ZNEWLAT(AVGDEF%n_active)
      REAL(KIND=JPRD)                 :: ZNEWLON(AVGDEF%n_active)
      REAL(KIND=JPRD)                 :: ZWAGONSTACK(AVGDEF%n_channels, SIZE(ZWAGON,2))
      INTEGER(KIND=JPIM)              :: JBLOCK, JX, JY, JCH, IIDX, ICENTER
      INTEGER(KIND=JPIB)              :: JBODY, IINDIR
      INTEGER(KIND=JPIM)              :: INEWBODIES_N
      INTEGER(KIND=JPIM)              :: IACTIVEHDR
      INTEGER(KIND=JPIM)              :: IACTIVEBODY(AVGDEF%n_channels)

      ! Please, no DrHook here: this routine is called quite a lot.

      ! Inspect each averaging block
      DO JBLOCK=1, SIZE(KMAP,1) / AVGDEF%size_mask_x
        ICENTER = KMAP((JBLOCK - 1) * AVGDEF%size_mask_x + AVGDEF%center_x, AVGDEF%center_y)
        IF (ICENTER > 0) THEN ! Check if the reference pixel exists, if not do nothing...
          IACTIVEHDR = 0
          IACTIVEBODY(:) = 0
          ZNEWZEN = 0._JPRD
          ZNEWAZI = 0._JPRD
          ZNEWSCAN = 0._JPRD
          ZNEWVALUE(:) = 0._JPRD
          ZNEWVALUE2(:) = 0._JPRD
          ! Accumulate values for the final average
          DO JX=(JBLOCK - 1)  * AVGDEF%size_mask_x + 1, JBLOCK * AVGDEF%size_mask_x
            DO JY=1, AVGDEF%size_mask_y
              IIDX = KMAP(JX, JY) ! Header index in ZENT, ZENTSUP...
              IF (IIDX > 0 .AND. AVGDEF%mask_values(JX - (JBLOCK - 1) * AVGDEF%size_mask_x, JY) > 0) THEN
                IACTIVEHDR = IACTIVEHDR + 1
                ZNEWSCAN = ZNEWSCAN + ZENTSUP(IIDX, KSCANPOSIDX)
                ZNEWZEN = ZNEWZEN + ZENTSUP(IIDX, KSATZENIDX)
                ZNEWAZI = ZNEWAZI + ZENTSUP(IIDX, KSATAZIIDX)
                ZNEWLAT(IACTIVEHDR) = ZENT(IIDX, NCILAT)
                ZNEWLON(IACTIVEHDR) = ZENT(IIDX, NCILON)
                ! Loop over the bodies (wagons)
                DO JBODY=KWAGON_IDX(IIDX), KWAGON_IDX(IIDX) + NINT(ZENT(IIDX, NCINLV)) -1
                  ! Find the corresponding index in the AVGDEF%avg_method array
                  IINDIR = 1
                  DO WHILE (AVGDEF%avg_method(1, IINDIR) /= ZWAGON(JBODY, KCHIDX) &
                          & .AND. IINDIR <= AVGDEF%n_channels)
                      IINDIR = IINDIR + 1
                  ENDDO
                  ! If the index is found, accumulate values (if required by the
                  ! avg_method)
                  IF (IINDIR <= AVGDEF%n_channels) THEN
                    IACTIVEBODY(IINDIR) = IACTIVEBODY(IINDIR) + 1
                    IF (AVGDEF%avg_method(2, IINDIR) == 1) THEN ! Simple averaging
                      ZNEWVALUE(IINDIR)  = ZNEWVALUE(IINDIR)  + ZWAGON(JBODY,KTBIDX)
                      ZNEWVALUE2(IINDIR) = ZNEWVALUE2(IINDIR) + ZWAGON(JBODY,KTBIDX)**2
                    ENDIF
                  ENDIF
                ENDDO
              ENDIF
            ENDDO
          ENDDO
          ! Average the obs values (bodies)
          INEWBODIES_N = 0
          DO JCH=1, AVGDEF%n_channels
            IF (IACTIVEBODY(JCH) == AVGDEF%n_active) THEN
              ! Find the corresponding index in the reference zwagon
              IINDIR = KWAGON_IDX(ICENTER)
              DO WHILE (AVGDEF%avg_method(1, JCH) /= ZWAGON(IINDIR, KCHIDX) &
                      & .AND. IINDIR < KWAGON_IDX(ICENTER+1))
                  IINDIR = IINDIR + 1
              ENDDO
              ! If the index is found, accumulate body values on the stack
              IF (IINDIR < KWAGON_IDX(ICENTER+1)) THEN
                INEWBODIES_N = INEWBODIES_N + 1
                ZWAGONSTACK(INEWBODIES_N, :) = ZWAGON(IINDIR, :)
                IF (AVGDEF%avg_method(2, JCH) == 1) THEN
                  ! Mean
                  ZWAGONSTACK(INEWBODIES_N, KTBIDX) = ZNEWVALUE(JCH) / AVGDEF%n_active
                  ! Standard deviation
                  ZWAGONSTACK(INEWBODIES_N, KSTDEVIDX) = SQRT( &
                    &   (AVGDEF%n_active / (AVGDEF%n_active - 1)) * &
                    &   (ZNEWVALUE2(JCH) / AVGDEF%n_active - &
                    &     ZWAGONSTACK(INEWBODIES_N, KTBIDX)**2) &
                    & )
                  ZWAGONSTACK(INEWBODIES_N, KNAVGIDX) = AVGDEF%n_active
                ELSE
                  ZWAGONSTACK(INEWBODIES_N, KSTDEVIDX) = 0
                  ZWAGONSTACK(INEWBODIES_N, KNAVGIDX) = 0
                ENDIF
              ENDIF
            ENDIF
          ENDDO
          ! If at least one body is found, update zwagon and zent...
          IF (INEWBODIES_N > 0) THEN
            ZENT(ICENTER, NCINLV) = INEWBODIES_N
            CALL AVERAGE_LONLAT(AVGDEF, ZNEWLON, ZNEWLAT, &
                              & ZENT(ICENTER, NCILON), ZENT(ICENTER, NCILAT))
            ZENTSUP(ICENTER, KSCANPOSIDX) = INT(ZNEWSCAN / AVGDEF%n_active)
            ZENTSUP(ICENTER, KSATZENIDX) = ZNEWZEN / AVGDEF%n_active
            ! We do not really want to average the azimuth angle... a simple
            ! average is not very smart. Instead, the azimtuh should be
            ! recalculated from the lon/lat
            ! ZENTSUP(ICENTER, KSATAZIIDX) = ZNEWAZI / AVGDEF%n_active
            ZWAGON(KWAGON_IDX(ICENTER):(KWAGON_IDX(ICENTER) + INEWBODIES_N - 1),:) = &
              & ZWAGONSTACK(1:INEWBODIES_N, :)
            CALL AppendToDataBundle(OUTDATA, ICENTER, KWAGON_IDX)
          ENDIF
        ENDIF 
      ENDDO

    END SUBROUTINE AVERAGE_ELEMENTS
    
    ! Average the longitude and latitude given in PNEWLONSa and PNEWLATS arrays.
    ! Uses spherical geometry.
    SUBROUTINE AVERAGE_LONLAT(AVGDEF, PNEWLONS, PNEWLATS, PLON, PLAT)
      TYPE(AvgMaskDef), INTENT(IN)    :: AVGDEF
      REAL(KIND=JPRD), INTENT(IN)     :: PNEWLONS(AVGDEF%n_active)
      REAL(KIND=JPRD), INTENT(IN)     :: PNEWLATS(AVGDEF%n_active)
      REAL(KIND=JPRD), INTENT(OUT)    :: PLON, PLAT
 
      REAL(KIND=JPRD)                 :: RADLONS(AVGDEF%n_active)
      REAL(KIND=JPRD)                 :: RADLATS(AVGDEF%n_active)
      REAL(KIND=JPRD)                 :: ZXS(AVGDEF%n_active)
      REAL(KIND=JPRD)                 :: ZYS(AVGDEF%n_active)
      REAL(KIND=JPRD)                 :: ZZS(AVGDEF%n_active)
      REAL(KIND=JPRD)                 :: ZX, ZY, ZZ, ZNORM

      ! Please, no DrHook here: this routine is called quite a lot.

      RADLONS = PNEWLONS * RADIANS
      RADLATS = PNEWLATS * RADIANS

      ! Convert to Cartesian coordinates
      ZXS = COS(RADLONS) * COS(RADLATS)
      ZYS = SIN(RADLONS) * COS(RADLATS)
      ZZS = SIN(RADLATS)

      ! Average in Cartesian coordinates
      ZX = SUM(ZXS) / AVGDEF%n_active
      ZY = SUM(ZYS) / AVGDEF%n_active
      ZZ = SUM(ZZS) / AVGDEF%n_active

      ! Normalize
      ZNORM = SQRT(ZX**2 + ZY**2 + ZZ**2)
      ZX = ZX / ZNORM
      ZY = ZY / ZNORM
      ZZ = ZZ / ZNORM

      ! Convert back to latitude/longitude
      PLAT = ASIN(MIN(1.0_JPRD,MAX(-1.0_JPRD,ZZ)))

      IF (ZZ == 1.0_JPRD) THEN
        PLON = 0.0_JPRD
      ELSE
        IF (ZX == 0) THEN
          IF (ZY > 0) THEN
            PLON = RPI / 2.
          ELSE
            PLON = -RPI / 2.
          ENDIF
        ELSE
          PLON = ATAN2(ZY,ZX)
        ENDIF
      ENDIF

      PLON = PLON / RADIANS
      PLAT = PLAT / RADIANS

    END SUBROUTINE AVERAGE_LONLAT

END SUBROUTINE RadAvgBodies

!=====================================================================

SUBROUTINE CalcSolarZenith(KOBS,KOUTIDX)
!**************************************************************************************************
! Subroutine/Function | CalcSolarZenith
! Source Filename     | bator_rad_postproc_mod.F90
! Author              | LF. Meunier (CNRM/GMAP/OBS)
! Creation Date       | 08/01/2014
!--------------------------------------------------------------------------------------------------
! Description : Calculate the solar zenith angle for each observation
!   KOBS        : Number of observations
!   KOUTIDX     : Index where the solar zenit angle is stored in ZENTSUP
!
!--------------------------------------------------------------------------------------------------
! History :
!**************************************************************************************************
  INTEGER(KIND=JPIM), INTENT(INOUT)     :: KOBS 
  INTEGER(KIND=JPIM), INTENT(IN)        :: KOUTIDX

  REAL(KIND=JPRD)                       :: ZHOOK_HANDLE
  INTEGER(KIND=JPIM)                    :: IDATE(6)
  TYPE(TDate)                           :: YLDATE, TNEWYEAR, TNEWYEAREVE
  INTEGER(KIND=JPIM)                    :: JHDR
  INTEGER(KIND=JPIM)                    :: ICURYEAR, IYEARDURATION
  REAL(KIND=JPRD)                       :: ZFRACYEAR(KOBS), ZDAYMIN(KOBS)
  REAL(KIND=JPRD)                       :: ZTST(KOBS), ZDECLIN(KOBS)

  IF (LHOOK) CALL DR_HOOK('CalcSolarZenith',0,ZHOOK_HANDLE)

  WRITE(batout,'("       Solar Zenith calculation is starting... ",I0," headers.")') &
    & KOBS

  ! Just in case there is nothing to do...
  IF (KOBS > 0) THEN

    ! Compute the fractional year (probably not very efficient...)
    ICURYEAR = HUGE(1_JPIM)
    DO JHDR = 1, KOBS
      ! Give a more usable date and time...
      YLDATE = NewDate(INT(ZENT(JHDR, NCIDAT)), INT(ZENT(JHDR, NCIETM)))
      IDATE  = ReturnDateArray(YLDATE)
      ! If necessary calculate the year begin/end
      IF (ICURYEAR /= IDATE(1)) THEN
        ICURYEAR = IDATE(1)
        TNEWYEAR = NewDate( (/ ICURYEAR, 1, 1, 0, 0, 0 /) )
        TNEWYEAREVE = NewDate( (/ ICURYEAR, 12, 31, 23, 59, 59 /) )
        IYEARDURATION = DiffDate(TNEWYEAREVE, TNEWYEAR)
      ENDIF
      ! Fractional year ?
      ZFRACYEAR(JHDR) = 2 * RPI *  REAL(DiffDate(YLDATE, TNEWYEAR), JPRD) & 
                      & / REAL(IYEARDURATION, JPRD)
      ! Number of minutes since the day started ?
      ZDAYMIN(JHDR) = REAL(IDATE(4), JPRD) * 60._JPRD + &
                    & REAL(IDATE(5), JPRD) + &
                    & REAL(IDATE(6), JPRD) / 60._JPRD
    ENDDO

    ! Compute the solar angle (probably more efficient)
    DO JHDR = 1, KOBS
      ! Equation of time (minutes)
      ZTST(JHDR) = 229.18_JPRD * (0.0000075_JPRD + &
                &                 0.001868_JPRD * COS(ZFRACYEAR(JHDR)) - &
                &                 0.032077_JPRD * SIN(ZFRACYEAR(JHDR)) - &
                &                 0.014615_JPRD * COS(2 * ZFRACYEAR(JHDR)) - &
                &                 0.040849_JPRD * SIN(2 * ZFRACYEAR(JHDR)) &
                &                )
      ! True solar time (minutes) (Note: here longitude is in degrees)
      ZTST(JHDR) = ZDAYMIN(JHDR) + ZTST(JHDR) + 4 * ZENT(JHDR, NCILON)
      ! True solar time (radians)
      ZTST(JHDR) = 2 * RPI * ZTST(JHDR) / 1440._JPRD - RPI
      ! Solar declination (radians)
      ZDECLIN(JHDR) = 0.006918_JPRD - 0.399912_JPRD * COS(ZFRACYEAR(JHDR)) + &
                    & 0.070257_JPRD * SIN(ZFRACYEAR(JHDR)) - &
                    & 0.006758_JPRD * COS(2 * ZFRACYEAR(JHDR)) + &
                    & 0.000907_JPRD * SIN(2 * ZFRACYEAR(JHDR)) - &
                    & 0.002697_JPRD * COS(3 * ZFRACYEAR(JHDR)) + &
                    & 0.001480_JPRD * SIN(3 * ZFRACYEAR(JHDR))
      ! Solar zenith angle
      ZENTSUP(JHDR, KOUTIDX) = ACOS( &
        &   SIN(ZENT(JHDR, NCILAT) * RADIANS) * SIN(ZDECLIN(JHDR)) + &
        &   COS(ZENT(JHDR, NCILAT) * RADIANS) * COS(ZDECLIN(JHDR)) * COS(ZTST(JHDR)) &
        & ) / RADIANS
    ENDDO
    
  ENDIF

  WRITE(batout,'("       Solar Zenith calculation is done...     ",I0," headers.")') &
    & KOBS

  IF (LHOOK) CALL DR_HOOK('CalcSolarZenith',1,ZHOOK_HANDLE)

END SUBROUTINE CalcSolarZenith

!=====================================================================

END MODULE BATOR_RAD_POSTPROC_MOD
!=====================================================================
