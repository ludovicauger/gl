!****************************************************************************
!*                                                                         **
!*                               COPYRIGHT                                 **
!*                     -=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-                     **
!*                                                                         **
!*                MPI-2 for Fujitsu VPP-C, VPP-CH, AP3000                  **
!*                                                                         **
!*    All Rights Reserved, Copyright (C) 1997,1998,1999 Fujitsu Limited    **
!*   -------------------------------------------------------------------   **
!*                                                                         **
!*                                                                         **
!*   Authors:  Pallas GmbH, Bruehl, Germany                                **
!*                                                                         **
!****************************************************************************
!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
!                                                                      !
! MPI-2 for Fujitsu VPP                                                ! 
!                                                                      !
! Main application include file (Fortran 77 and Fortran 90)            !
!                                                                      !
!                                                                      !
! $Revision: 1.1.1.1 $
!                                                                      !
! $Date: 1999/09/06 13:47:03 $
!                                                                      !
! $Id: mpif.h,v 1.1.1.1 1999/09/06 13:47:03 thomas Exp $
!                                                                      !
!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
!                                                                      !
! MPI-1.1 definitions                                                  !
!                                                                      !
!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
!
! Comparison results
!
      integer MPI_IDENT, MPI_CONGRUENT, MPI_SIMILAR, MPI_UNEQUAL
      parameter (MPI_IDENT=0, MPI_CONGRUENT=1, MPI_SIMILAR=2)
      parameter (MPI_UNEQUAL=3)
!
! Predefined data types
!
      integer MPI_DATATYPE_NULL
      integer MPI_INTEGER, MPI_REAL, MPI_DOUBLE_PRECISION
      integer MPI_COMPLEX, MPI_DOUBLE_COMPLEX, MPI_LOGICAL
      integer MPI_CHARACTER, MPI_BYTE, MPI_PACKED
      integer MPI_2REAL, MPI_2DOUBLE_PRECISION, MPI_2INTEGER
      integer MPI_2COMPLEX, MPI_2DOUBLE_COMPLEX
! optional types
      integer MPI_INTEGER1, MPI_INTEGER2, MPI_INTEGER4
      integer MPI_INTEGER8
      integer MPI_REAL4, MPI_REAL8, MPI_REAL16
      integer MPI_COMPLEX8, MPI_COMPLEX16, MPI_COMPLEX32
! special types
      integer MPI_LB, MPI_UB
!
! C types
      integer MPI_CHAR, MPI_UNSIGNED_CHAR, MPI_SHORT
      integer MPI_UNSIGNED_SHORT, MPI_INT, MPI_UNSIGNED
      integer MPI_LONG, MPI_UNSIGNED_LONG, MPI_FLOAT, MPI_DOUBLE
      integer MPI_LONG_DOUBLE, MPI_LONG_LONG_INT, MPI_FLOAT_INT
      integer MPI_DOUBLE_INT, MPI_LONG_INT, MPI_SHORT_INT 
      integer MPI_2INT, MPI_LONG_DOUBLE_INT

      parameter (MPI_DATATYPE_NULL=0)
      parameter (MPI_CHAR=1, MPI_UNSIGNED_CHAR=2, MPI_SHORT=4)
      parameter (MPI_UNSIGNED_SHORT=5, MPI_INT=6, MPI_UNSIGNED=7)
      parameter (MPI_LONG=8, MPI_UNSIGNED_LONG=9, MPI_FLOAT=10)
      parameter (MPI_DOUBLE=11)
      parameter (MPI_LONG_DOUBLE=12, MPI_LONG_LONG_INT=13)
      parameter (MPI_FLOAT_INT=17)
      parameter (MPI_DOUBLE_INT=18, MPI_LONG_INT=19)
      parameter (MPI_SHORT_INT=20) 
      parameter (MPI_2INT=21, MPI_LONG_DOUBLE_INT=22)

      parameter (MPI_LB=15, MPI_UB=16)
      parameter (MPI_INTEGER=28, MPI_REAL=26, MPI_DOUBLE_PRECISION=27)
      parameter (MPI_COMPLEX=23, MPI_DOUBLE_COMPLEX=24, MPI_LOGICAL=25)
      parameter (MPI_CHARACTER=1, MPI_BYTE=3, MPI_PACKED=14)
      parameter (MPI_2INTEGER=29, MPI_2COMPLEX=30)
      parameter (MPI_2DOUBLE_COMPLEX=31)
      parameter (MPI_2REAL=32, MPI_2DOUBLE_PRECISION=33)
      parameter (MPI_INTEGER1=34, MPI_INTEGER2=35, MPI_INTEGER4=36)
      parameter (MPI_INTEGER8=37)
      parameter (MPI_REAL4=38, MPI_REAL8=39, MPI_REAL16=40)
      parameter (MPI_COMPLEX8=41, MPI_COMPLEX16=42)
      parameter (MPI_COMPLEX32=43)
!
! Groups
!
      integer MPI_GROUP_NULL, MPI_GROUP_EMPTY
      parameter (MPI_GROUP_NULL=0, MPI_GROUP_EMPTY=90)
!
! Communicators
!
      integer MPI_COMM_NULL, MPI_COMM_WORLD, MPI_COMM_SELF
      parameter (MPI_COMM_NULL=0, MPI_COMM_WORLD=91, MPI_COMM_SELF=92)
!
! Combiner operations
!
      integer MPI_OP_NULL, MPI_MAX, MPI_MIN, MPI_SUM
      integer MPI_PROD, MPI_LAND, MPI_BAND, MPI_LOR
      integer MPI_BOR, MPI_LXOR, MPI_BXOR
      integer MPI_MINLOC, MPI_MAXLOC, MPI_REPLACE
      parameter (MPI_OP_NULL=0, MPI_MAX=100, MPI_MIN=101, MPI_SUM=102)
      parameter (MPI_PROD=103, MPI_LAND=104, MPI_BAND=105, MPI_LOR=106)
      parameter (MPI_BOR=107, MPI_LXOR=108, MPI_BXOR=109)
      parameter (MPI_MINLOC=110, MPI_MAXLOC=111, MPI_REPLACE=112)
!
! Attribute key values
!
      integer MPI_KEYVAL_INVALID, MPI_TAG_UB, MPI_HOST
      integer MPI_IO, MPI_WTIME_IS_GLOBAL
      parameter (MPI_KEYVAL_INVALID=0, MPI_TAG_UB=80, MPI_HOST=82)
      parameter (MPI_IO=84, MPI_WTIME_IS_GLOBAL=86)
! Null copy/delete routines
      external MPI_NULL_COPY_FN, MPI_NULL_DELETE_FN, MPI_DUP_FN

!
!     All other MPI routines are subroutines
      double precision MPI_WTIME, MPI_WTICK
      external MPI_WTIME, MPI_WTICK

!
! Various max string lengths
!
      integer MPI_MAX_PROCESSOR_NAME, MPI_MAX_ERROR_STRING
      parameter (MPI_MAX_PROCESSOR_NAME=255, MPI_MAX_ERROR_STRING=511)
!
! Various constants
!
! MPI_BOTTOM needs to be a valid address; we put it into a common
! block and make sure it is not dynamic
!
      integer MPI_UNDEFINED, MPI_BOTTOM, MPI_BSEND_OVERHEAD
      parameter (MPI_UNDEFINED=-32766, MPI_BSEND_OVERHEAD=512)
      COMMON /MPIPRIV/ MPI_BOTTOM 
      SAVE /MPIPRIV/
!
! Topology types
!
      integer MPI_GRAPH, MPI_CART
      parameter(MPI_GRAPH=1, MPI_CART=2)
!
! Process/tag wildcards
!
      integer MPI_PROC_NULL, MPI_ANY_SOURCE, MPI_ANY_TAG
      parameter (MPI_PROC_NULL=-1, MPI_ANY_SOURCE=-2, MPI_ANY_TAG=-1)
!
! Error handlers
!
      integer MPI_ERRHANDLER_NULL, MPI_ERRORS_ARE_FATAL
      integer MPI_ERRORS_RETURN, MPIR_ERRORS_WARN
      parameter (MPI_ERRHANDLER_NULL=0, MPI_ERRORS_ARE_FATAL=119)
      parameter (MPI_ERRORS_RETURN=120, MPIR_ERRORS_WARN=121)
!
! Requests
!
      integer MPI_REQUEST_NULL
      parameter (MPI_REQUEST_NULL=0)
!
! Status
!
      INTEGER MPI_SOURCE, MPI_TAG, MPI_ERROR
      PARAMETER(MPI_SOURCE=2, MPI_TAG=3, MPI_ERROR=4)
      INTEGER MPI_STATUS_SIZE
      PARAMETER (MPI_STATUS_SIZE=4)
!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
!                                                                      !
! MPI-2.0 definitions                                                  !
!                                                                      !
!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
!
! Version number
!
      integer MPI_VERSION, MPI_SUBVERSION
      parameter (MPI_VERSION=2, MPI_SUBVERSION=0)
!
! Sizes of datatypes
!
      integer MPI_ADDRESS_KIND, MPI_INTEGER_KIND, MPI_OFFSET_KIND
      parameter (MPI_ADDRESS_KIND=8, MPI_INTEGER_KIND=4)
      parameter (MPI_OFFSET_KIND=8)
!
! C datatypes
!
      integer MPI_WCHAR, MPI_SIGNED_CHAR, MPI_UNSIGNED_LONG_LONG
      parameter (MPI_WCHAR=130, MPI_SIGNED_CHAR=131)
      parameter (MPI_UNSIGNED_LONG_LONG=132)
!
! Weird statuses
!
      integer MPI_STATUS_IGNORE, MPI_STATUSES_IGNORE
      common /MPIPRIV/ MPI_STATUS_IGNORE, MPI_STATUSES_IGNORE
!
! Info objects
!
      integer MPI_INFO_NULL, MPI_MAX_INFO_KEY, MPI_MAX_INFO_VAL
      parameter(MPI_INFO_NULL=0, MPI_MAX_INFO_KEY=255)
      parameter(MPI_MAX_INFO_VAL=511)
!
! Process creation
!
      integer MPI_ARGV_NULL, MPI_ARGVS_NULL
      common /MPIPRIV/ MPI_ARGV_NULL, MPI_ARGVS_NULL
      integer MPI_ERRCODES_IGNORE
      common /MPIPRIV/ MPI_ERRCODES_IGNORE
      integer MPI_MAX_PORT_NAME
      parameter (MPI_MAX_PORT_NAME=255)
 
!
! Array distributions and element orders
!
      integer MPI_DISTRIBUTE_DFLT_DARG, MPI_DISTRIBUTE_BLOCK
      integer MPI_DISTRIBUTE_CYCLIC, MPI_DISTRIBUTE_NONE
      integer MPI_ORDER_C, MPI_ORDER_FORTRAN
      parameter (MPI_DISTRIBUTE_DFLT_DARG=0, MPI_DISTRIBUTE_BLOCK=1)
      parameter (MPI_DISTRIBUTE_CYCLIC=2, MPI_DISTRIBUTE_NONE=3)
      parameter (MPI_ORDER_C=0, MPI_ORDER_FORTRAN=1)
! 
! New predefined communicator attributes
!
      integer MPI_UNIVERSE_SIZE, MPI_APPNUM, MPI_LASTUSEDCODE
      parameter (MPI_UNIVERSE_SIZE=88, MPI_APPNUM=138)
      parameter (MPI_LASTUSEDCODE=135)
!
! Windows
!
      integer MPI_WIN_NULL
      integer MPI_WIN_BASE, MPI_WIN_SIZE, MPI_WIN_DISP_UNIT
      parameter (MPI_WIN_NULL=0)
      parameter (MPI_WIN_BASE=122, MPI_WIN_SIZE=124)
      parameter (MPI_WIN_DISP_UNIT=126)
!
! Assertion tags & lock types
!
      integer MPI_MODE_NOCHECK, MPI_MODE_NOPRECEDE, MPI_MODE_NOSTORE
      integer MPI_MODE_NOPUT, MPI_MODE_NOSUCCEED
      integer MPI_LOCK_EXCLUSIVE, MPI_LOCK_SHARED
      parameter (MPI_MODE_NOCHECK=1,MPI_MODE_NOPRECEDE=2)
      parameter (MPI_MODE_NOSTORE=4,  MPI_MODE_NOPUT=8)
      parameter (MPI_MODE_NOSUCCEED=16)
      parameter (MPI_LOCK_EXCLUSIVE=1, MPI_LOCK_SHARED=2)
!
! Root & in-place constants for collective ops
!
      integer MPI_ROOT, MPI_IN_PLACE
      parameter (MPI_ROOT=-32)
      common /MPIPRIV/ MPI_IN_PLACE
!
! Maximum length of object names
!
      integer MPI_MAX_OBJECT_NAME
      parameter (MPI_MAX_OBJECT_NAME=127)
!
! Thread support constants
!
      integer MPI_THREAD_SINGLE, MPI_THREAD_FUNNELED
      integer MPI_THREAD_SERIALIZED, MPI_THREAD_MULTIPLE
      parameter (MPI_THREAD_SINGLE=0, MPI_THREAD_FUNNELED=1)
      parameter (MPI_THREAD_SERIALIZED=2, MPI_THREAD_MULTIPLE=3)
!
! Type constructor code
!
      integer MPI_COMBINER_NAMED, MPI_COMBINER_DUP
      integer MPI_COMBINER_CONTIGUOUS, MPI_COMBINER_VECTOR
      integer MPI_COMBINER_HVECTOR_INTEGER, MPI_COMBINER_HVECTOR
      integer MPI_COMBINER_INDEXED, MPI_COMBINER_HINDEXED_INTEGER 
      integer MPI_COMBINER_HINDEXED, MPI_COMBINER_INDEXED_BLOCK
      integer MPI_COMBINER_STRUCT_INTEGER, MPI_COMBINER_STRUCT
      integer MPI_COMBINER_SUBARRAY, MPI_COMBINER_DARRAY
      integer MPI_COMBINER_F90_REAL, MPI_COMBINER_F90_COMPLEX
      integer MPI_COMBINER_F90_INTEGER, MPI_COMBINER_RESIZED
      parameter (MPI_COMBINER_NAMED=2312, MPI_COMBINER_DUP=2313)
      parameter (MPI_COMBINER_CONTIGUOUS=2314)
      parameter (MPI_COMBINER_VECTOR=2315)
      parameter (MPI_COMBINER_HVECTOR_INTEGER=2316)
      parameter (MPI_COMBINER_HVECTOR=2317)
      parameter (MPI_COMBINER_INDEXED=2318)
      parameter (MPI_COMBINER_HINDEXED_INTEGER=2319) 
      parameter (MPI_COMBINER_HINDEXED=2320)
      parameter (MPI_COMBINER_INDEXED_BLOCK=2321)
      parameter (MPI_COMBINER_STRUCT_INTEGER=2322)
      parameter (MPI_COMBINER_STRUCT=2323)
      parameter (MPI_COMBINER_SUBARRAY=2324)
      parameter (MPI_COMBINER_DARRAY=2325)
      parameter (MPI_COMBINER_F90_REAL=2326)
      parameter (MPI_COMBINER_F90_COMPLEX=2327)
      parameter (MPI_COMBINER_F90_INTEGER=2328)
      parameter (MPI_COMBINER_RESIZED=2329)
!
! File object
!
      integer MPI_FILE_NULL
      parameter (MPI_FILE_NULL=0)
!
! Various I/O constants
!
      integer MPI_DISPLACEMENT_CURRENT
      integer MPI_MAX_DATAREP_STRING
      integer MPI_CONVERSION_FN_NULL
      parameter (MPI_DISPLACEMENT_CURRENT=-77)
      parameter (MPI_MAX_DATAREP_STRING=255)
      parameter (MPI_CONVERSION_FN_NULL=0)
      
!
! File amodes
!
      integer MPI_MODE_APPEND, MPI_MODE_CREATE, MPI_MODE_DELETE_ON_CLOSE
      integer MPI_MODE_EXCL, MPI_MODE_RDONLY, MPI_MODE_RDWR
      integer MPI_MODE_SEQUENTIAL, MPI_MODE_UNIQUE_OPEN, MPI_MODE_WRONLY
      parameter (MPI_MODE_APPEND=1, MPI_MODE_CREATE=2)
      parameter (MPI_MODE_DELETE_ON_CLOSE=4)
      parameter (MPI_MODE_EXCL=8, MPI_MODE_RDONLY=16, MPI_MODE_RDWR=32)
      parameter (MPI_MODE_SEQUENTIAL=64, MPI_MODE_UNIQUE_OPEN=128)
      parameter (MPI_MODE_WRONLY=256)
!
! Seek positioning constants
!
      integer MPI_SEEK_SET, MPI_SEEK_CUR, MPI_SEEK_END
      parameter (MPI_SEEK_SET=0, MPI_SEEK_CUR=1, MPI_SEEK_END=2)
!
! MPI Typeclass definitions
!
      integer MPI_TYPECLASS_INTEGER, MPI_TYPECLASS_REAL
      integer MPI_TYPECLASS_COMPLEX
      parameter (MPI_TYPECLASS_INTEGER=1, MPI_TYPECLASS_REAL=2)
      parameter (MPI_TYPECLASS_COMPLEX=4)

!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
!                                                                      !
! MPI-2.0 error codes                                                  !
!                                                                      !
!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
      integer MPI_SUCCESS, MPI_ERR_BUFFER, MPI_ERR_COUNT
      integer MPI_ERR_TYPE, MPI_ERR_TAG, MPI_ERR_COMM
      integer MPI_ERR_RANK, MPI_ERR_ROOT, MPI_ERR_GROUP
      integer MPI_ERR_OP, MPI_ERR_TOPOLOGY, MPI_ERR_DIMS
      integer MPI_ERR_ARG, MPI_ERR_UNKNOWN
      integer MPI_ERR_TRUNCATE, MPI_ERR_OTHER
      integer MPI_ERR_INTERN, MPI_ERR_IN_STATUS
      integer MPI_ERR_PENDING, MPI_ERR_REQUEST
      integer MPI_ERR_SPAWN, MPI_ERR_PORT
      integer MPI_ERR_SERVICE, MPI_ERR_NAME
      integer MPI_ERR_KEYVAL, MPI_ERR_INFO
      integer MPI_ERR_INFO_NOKEY, MPI_ERR_INFO_KEY
      integer MPI_ERR_INFO_VALUE, MPI_ERR_NO_MEM
      integer MPI_ERR_WIN, MPI_ERR_BASE, MPI_ERR_SIZE
      integer MPI_ERR_DISP, MPI_ERR_LOCKTYPE
      integer MPI_ERR_ASSERT, MPI_ERR_RMA_CONFLICT
      integer MPI_ERR_RMA_SYNC, MPI_ERR_FILE
      integer MPI_ERR_NOT_SAME, MPI_ERR_AMODE
      integer MPI_ERR_UNSUPPORTED_DATAREP
      integer MPI_ERR_UNSUPPORTED_OPERATION
      integer MPI_ERR_NO_SUCH_FILE, MPI_ERR_FILE_EXISTS
      integer MPI_ERR_BAD_FILE, MPI_ERR_ACCESS
      integer MPI_ERR_NO_SPACE, MPI_ERR_QUOTA
      integer MPI_ERR_READ_ONLY, MPI_ERR_FILE_IN_USE
      integer MPI_ERR_DUP_DATAREP, MPI_ERR_CONVERSION
      integer MPI_ERR_IO, MPI_ERR_NOT_IMPLEMENTED
      integer MPI_ERR_LASTCODE

      parameter (MPI_SUCCESS=0, MPI_ERR_BUFFER=1, MPI_ERR_COUNT=2)
      parameter (MPI_ERR_TYPE=3, MPI_ERR_TAG=4, MPI_ERR_COMM=5)
      parameter (MPI_ERR_RANK=6, MPI_ERR_ROOT=7, MPI_ERR_GROUP=8)
      parameter (MPI_ERR_OP=9, MPI_ERR_TOPOLOGY=10, MPI_ERR_DIMS=11)
      parameter (MPI_ERR_ARG=12, MPI_ERR_UNKNOWN=13)
      parameter (MPI_ERR_TRUNCATE=14, MPI_ERR_OTHER=15)
      parameter (MPI_ERR_INTERN=16, MPI_ERR_IN_STATUS=17)
      parameter (MPI_ERR_PENDING=18, MPI_ERR_REQUEST=19)
      parameter (MPI_ERR_SPAWN=20, MPI_ERR_PORT=21)
      parameter (MPI_ERR_SERVICE=22, MPI_ERR_NAME=23)
      parameter (MPI_ERR_KEYVAL=24, MPI_ERR_INFO=25)
      parameter (MPI_ERR_INFO_NOKEY=26, MPI_ERR_INFO_KEY=27)
      parameter (MPI_ERR_INFO_VALUE=28, MPI_ERR_NO_MEM=29)
      parameter (MPI_ERR_WIN=30, MPI_ERR_BASE=31, MPI_ERR_SIZE=32)
      parameter (MPI_ERR_DISP=33, MPI_ERR_LOCKTYPE=34)
      parameter (MPI_ERR_ASSERT=35, MPI_ERR_RMA_CONFLICT=36)
      parameter (MPI_ERR_RMA_SYNC=37, MPI_ERR_FILE=38)
      parameter (MPI_ERR_NOT_SAME=39, MPI_ERR_AMODE=40)
      parameter (MPI_ERR_UNSUPPORTED_DATAREP=41)
      parameter (MPI_ERR_UNSUPPORTED_OPERATION=42)
      parameter (MPI_ERR_NO_SUCH_FILE=43, MPI_ERR_FILE_EXISTS=44)
      parameter (MPI_ERR_BAD_FILE=45, MPI_ERR_ACCESS=46)
      parameter (MPI_ERR_NO_SPACE=47, MPI_ERR_QUOTA=48)
      parameter (MPI_ERR_READ_ONLY=49, MPI_ERR_FILE_IN_USE=50)
      parameter (MPI_ERR_DUP_DATAREP= 51, MPI_ERR_CONVERSION=52)
      parameter (MPI_ERR_IO=53, MPI_ERR_NOT_IMPLEMENTED=54)
      parameter (MPI_ERR_LASTCODE=2828)



