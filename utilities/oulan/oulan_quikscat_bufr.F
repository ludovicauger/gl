      SUBROUTINE OULAN_QUIKSCAT_BUFR(KNBMESS,PLATN,PLATS,PLONO,PLONE)
!-----------------------------------------------------------------------
      IMPLICIT LOGICAL(L)

#include "oulan_pardimo.h"
#include "oulan_yomtomv.h"
#include "oulan_yompin.h"
#include "oulan_yomdirs.h"
#include "oulan_yomnbob.h"
#include "oulan_yomdate.h"
#include "oulan_yomcsts.h"

      INTEGER    KNBMESS
      REAL       PLATN , PLATS , PLONO , PLONE

      CHARACTER  CL_TYPE_MESS     *  20 , CL_VERS_MESS     *   20
      CHARACTER  CL_MIN_DATE      *  14 , CL_MAX_DATE      *   14
      CHARACTER  CL_LAST_ARRIVED  *   1 , CL_NULL          *    5
      CHARACTER  CL_FROM          *   1 , CL_ORDER         *    1
      CHARACTER  CL_BASE          *   1 , CL_WHERE         * 1023
      CHARACTER  CL_AUTORISATION  *  30 , CL_FIC           *    5

      INTEGER    I_PAS_DE_TPS , I_NB_PARAM , I_TYPE_SORTIE , I_NBRE_STAT
      INTEGER    I_CODE_RETOUR_EXT

      DOUBLE PRECISION  DL_MIN_LAT , DL_MAX_LAT
      DOUBLE PRECISION  DL_MIN_LON , DL_MAX_LON

#include "oulan_yombitu.h"

!-----------------------------------------------------------------------

!  Initialisations des arguments de la fonction d'extraction
!  ---------------------------------------------------------

      CL_TYPE_MESS( 1:10) = 'QUIKSCAT  '
      CL_TYPE_MESS(11:20) = '          '
      CL_VERS_MESS        = '%                   '
      CL_MIN_DATE         = CDATDEB(2)
      CL_MAX_DATE         = CDATFIN(2)
      CL_AUTORISATION     = 'OPER                          '
      CL_LAST_ARRIVED     = 'Y'
      CL_FIC              = 'BRUT'//CHAR(0)
      CL_NULL             = 'NULL'//CHAR(0)

      CL_WHERE            = '?'
      CL_FROM             = '?'
      CL_ORDER            = '?'
      CL_BASE             = 'Y'

      I_PAS_DE_TPS        = 0
      I_NB_PARAM          = 0
      I_TYPE_SORTIE       = 2
      I_NBRE_STAT         = 0

      DL_MIN_LAT          = PLATS
      DL_MAX_LAT          = PLATN
      DL_MIN_LON          = PLONO
      DL_MAX_LON          = PLONE

!-----------------------------------------------------------------------

!  Extraction
!  ----------

      IF ( LCUTOFF ) 
     &   CL_WHERE  = ' AND DATE_INSERT < ''' // CDATFIN(4) // ''' '

      CALL RDLLTDOMBUFRCLAUSE( CL_TYPE_MESS , CL_VERS_MESS ,
     &  CL_MIN_DATE , CL_MAX_DATE , CL_AUTORISATION ,
     &  CL_LAST_ARRIVED , I_PAS_DE_TPS , CL_NULL , I_NB_PARAM , CL_FIC ,
     &  CL_NULL , CL_NULL , I_TYPE_SORTIE ,KNBMESS , DL_MIN_LAT ,
     &  DL_MAX_LAT , DL_MIN_LON , DL_MAX_LON , CL_NULL , I_NBRE_STAT ,
     &  CL_FROM , CL_WHERE , CL_ORDER , CL_BASE , I_CODE_RETOUR_EXT )

      IF ( I_CODE_RETOUR_EXT.NE.0 .AND. I_CODE_RETOUR_EXT.NE.1 )
     &  PRINT 101,I_CODE_RETOUR_EXT
 101  FORMAT(/,' Probleme lors de l''extraction BUFR des QUIKSCAT ',
     &       ' I_CODE_RETOUR_EXT = ',I2,/)

!-----------------------------------------------------------------------

      RETURN
      END
