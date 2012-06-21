MODULE YOMRCOEF


#include "tsmbkind.h"

IMPLICIT NONE

SAVE

!   -----------------------------------------------------------------

!*   Logical switches for writing and reading the radiation coefficients
!    in file or in core

!    LRCOEF                       : switch for write out and read
!                                   the radiation coefficients in file
!    LIORC                        : switch for write out and read
!                                   the radiation coefficients in-core

!*   Logical switch connected with the simplified radiation

!    LTLADDIA    : switch for using diabatic adjoint and then reading
!                  rad.coef. at each time step when LRAYSP
!    LGLOBRAD    : switch to compute the global mean for the thermal
!                  radiation matrix

!*   Number of arrays for radiation coefficients

!    NG3SR                        : number of 3D fields (NFLEV)
!    NGMTR                        : number of matrices (0:NFLEV,0:NFLEV)
!    NLATWR                       : number of latitude to be written
!    NLATRD                       : number of latitude to be read

!*   Packing factors and mio package files

!    NPCKFSR                      : packing factor for 3D fields
!    NPCKFTHR                     : packing factor for matrices
!    NEXPBSR                      : number of bits used for exponent when
!                                   packing
!    NEXPBTHR                     : number of bits used for exponent when
!                                   packing
!    NIOGPTR                      : mio package file reference for 3D fields
!    NIOGPSR                      : mio package file reference for matrices
!    CIOGPTR                      : pathname for 3D fields
!    CIOGPSR                      : pathname for matrices

!*   Buffer for radiation coefficients

!    NLENGSRB                       : length of buffer for 3D solar radiation
!                                     coefficients and correction for thermal
!                                     radiation
!    NLENGTRB                       : length of buffer for matrix of thermal
!                                     radiation coefficients
!    SOLRAD(NLENGSRB)               : buffer for 3D fields
!    THERRAD(NSLBR/NGPBLKS/1,NLENGTRB): buffer for matrix
!    NSTAGSRB(NDGSA:NDGEN)          : start adresses for packets within buffer
!                                     for 3D fields

!*   Buffer for simplified thermal radiation

!    TRWEIGHT(NFLEVG+1,NFLEVG+1) : buffer for sum of mean weights
!                                  for the whole domain
!    TRMATSUM(NFLEVG+1,NFLEVG+1) : buffer for sum of thermal radiation
!                                  matrices for the whole domain

LOGICAL LRCOEF
LOGICAL LIORC
LOGICAL LTLADDIA
LOGICAL LGLOBRAD

INTEGER_M :: NG3SR
INTEGER_M :: NGMTR
INTEGER_M :: NLATWR
INTEGER_M :: NLATRD

INTEGER_M :: NPCKFSR
INTEGER_M :: NPCKFTHR
INTEGER_M :: NEXPBSR
INTEGER_M :: NEXPBTHR
INTEGER_M :: NIOGPSR
INTEGER_M :: NIOGPTR
CHARACTER*120 CIOGPSR
CHARACTER*120 CIOGPTR

INTEGER_M :: NLENGSRB
INTEGER_M :: NLENGTRB

REAL_B,ALLOCATABLE:: SOLRAD(:)
INTEGER_M,ALLOCATABLE:: NSTAGSRB(:)
REAL_B,ALLOCATABLE:: THERRAD(:,:)

REAL_B,ALLOCATABLE:: TRWEIGHT(:,:)
REAL_B,ALLOCATABLE:: TRMATSUM(:,:)

!   ----------------------------------------------------------------
END MODULE YOMRCOEF
