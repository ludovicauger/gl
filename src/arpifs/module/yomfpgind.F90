MODULE YOMFPGIND

USE PARKIND1  ,ONLY : JPIM

IMPLICIT NONE

SAVE

!     ------------------------------------------------------------------

! * Some variables used in FULL-POS in the arrival geometry DM-distribution:

! NFPRGPNUM     : for processor number "jroc", NFPRGPNUM(jroc)
!                 is the "NFPRGPL" of the processor number "jroc".
! NFPRGPIND     : if "iloc" is the DM-local index in a
!                 NFPRGPL-array and "jroc" the processor,
!                 NFPRGPIND(iloc,jroc) gives the DM-global index "iglo"
!                 in a NFPRGPG-array.
! See YOMFPG for comments about NFPRGPL and NFPRGPG.
! NFP2SEND      : Number of points my source distribution will send to the target distribution
! NFP2RECV      : Number of points my target distribution will get from the source distribution
! NFP2SENDG     : Number of points of a global field to send to the target distribution
! NFPSOURCE     : local indexes of the gridpoints in my source task to send to the target distribution
! NFPTARGET     : Local indexes of the gridpoints in my target task to get from the source distribution
! NFPSOURCEG    : global indexes of the gridpoints to send to the target distribution

INTEGER(KIND=JPIM),ALLOCATABLE,TARGET:: NFPRGPNUM(:)
INTEGER(KIND=JPIM),ALLOCATABLE,TARGET:: NFPRGPIND(:,:)

! * Some variables used in FULL-POS in the departure geometry DM-distribution:

! NFPRGPNUM_DEP  : cf. NFPRGPNUM
! NFPRGPIND_DEP  : cf. NFPRGPIND
INTEGER(KIND=JPIM),ALLOCATABLE,TARGET:: NFPRGPNUM_DEP(:)
INTEGER(KIND=JPIM),ALLOCATABLE,TARGET:: NFPRGPIND_DEP(:,:)

INTEGER(KIND=JPIM),ALLOCATABLE:: NFP2SEND(:)
INTEGER(KIND=JPIM),ALLOCATABLE:: NFP2RECV(:)
INTEGER(KIND=JPIM),ALLOCATABLE:: NFP2SENDG(:)
INTEGER(KIND=JPIM),ALLOCATABLE:: NFPSOURCE(:,:)
INTEGER(KIND=JPIM),ALLOCATABLE:: NFPTARGET(:,:)
INTEGER(KIND=JPIM),ALLOCATABLE:: NFPSOURCEG(:,:)
!     ------------------------------------------------------------------      
END MODULE YOMFPGIND
