/***************************************************************************\
***************************************************************************** 
**                                                                         **
**                          FUJITSU SYSTEMS EUROPE                         **
**                     -=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-                     **
**                                                                         **
**   VPP500 Message Passing prototypes - Pierre Lagier, FSE - March 1993   **
**   Copyright Fujitsu System Business Europe, 1993                        **
**   -------------------------------------------------------------------   **
**         !THIS IS UNPUBLISHED PROPRIETARY SOURCE CODE OF F.S.E.!         **
**         The copyright notice above does not evidence any actual         **
**         or intended externation of such source code.                    **
**                                                                         **
*****************************************************************************
**                                                                         **
**   History                                                               **
**                                                                         **
**   Who        When        Why                                            **
**   ---        ----        ---                                            **
**   P.Lagier   28/03/93    Initial release                                **
**   P.Lagier   12/04/93    Change of PROC definition                      **
**   P.Lagier   01/06/93    Add of VPP_init and VPP_release                **
**   W.Krotz    03/06/93    Add of OK, ANYID, ANYTYPE definitions          **
**   W.Krotz    05/07/93    Add of <stdio.h> #ifdef                        **
**   P.Lagier   05/01/94    Add of VPP_RecvInfo service                    **
**   P.Lagier   05/01/94    Add of VPP_RecvMask service                    **
**   P.Lagier   20/01/95    Add of VPP_SendProbe service                   **
**   P.Lagier   14/02/95    Add of VPP_StartNodes/NodesReady services      **
**   P.Lagier   18/08/95    Add of VPP_Evt... services                     **
**   P.Lagier   09/09/95    Add of services to support MPI                 **
**   P.Lagier   04/02/96    VPP-300 version                                **
**   P.Lagier   10/06/96    VPP-VX/300/700 unified version - MPLib_2.0     **
**                                                                         **
*****************************************************************************
\***************************************************************************/

#ifndef _STDIO_H
#include <stdio.h>
#endif
#ifndef _UNISTD_H
#include <unistd.h>
#endif

#define WORD_SIZE        4        /* number of bytes per word              */
#define MAX_PES          256      /* maximum number of processing elements */
#define MAX_PROCS_PER_PE 1        /* maximum number of NODE process per pe.*/
#define MAX_GROUPS       16       /* maximum number of process per group   */

#define UNDEFINED        0        /* package is in an undefined state      */
#define MASTER           1        /* package initialized in master mode    */
#define NODE             2        /* package initialized in slave mode     */
#define OK               0        /* package function ok return value      */
#define UNKNOWN         -1        /* Variable not initialized              */
#define CALL_FAILED     -1        /* package function not completed        */
#define ANYID          (PROC)(-1) /* any sender message selection criteria */
#define ANYTYPE         (-1)      /* any type message selection criteria   */

/** Events logger specific definitions **/

#define EVT_FORBIDEN    0         /* The "forbiden" event key...           */
#define EVT_SND_KEY    -1         /* specific event to catch VPP_Send      */
#define EVT_RCV_KEY    -2         /* specific event to catch VPP_Receive   */
#define EVT_BRR_KEY    -3         /* specific event to catch VPP_Barrier   */
#define EVT_TYPE_SINGLE 1         /* to log a single event                 */
#define EVT_TYPE_PAIR   2         /* Start-Stop based events               */
#define EVT_TYPE_CONT   3         /* Continuous sequence                   */
#define EVT_START_FLAG  1         /* To store the 1st occurence of a pair  */
#define EVT_STOP_FLAG   2         /* To store the 2nd occurence of a pair  */
#define EVT_CONT_FLAG   3         /* To store continuous events            */


/** Types definitions **/

typedef int   PROC;               /* Uniq active process node identifier   */
typedef int   PEn;                /* Processing element number             */ 
typedef int   TMSG;               /* Uniq ID of send/receive queue request */
typedef int   DRWD;               /* A direct write request id             */
typedef int   DRRD;               /* A direct read  request id             */
typedef uint  ADDRP;              /* Address of a data area in memory      */


/***************************************************************************/
/*********************** MPLIB 2.0.0 user interface ************************/ 
/***************************************************************************/

#define MPLIB_VERSION "MPLIB-sr2.0.0"

extern char *VPP_MPLibVersion (void);  /*  MPLib string version            */

extern int VPP_MPlibCheckVersion (  /*  Checks version coherency           */
    char *                   /* Given version, typically MPLIB_VERSION     */
    );

extern char *VPP_SerialNumber (void);  /*  Computer identification         */

extern void *VPP_MemCopy (   /* Fast vector copy in place of memcpy        */
    void *,                  /* Destination                                */
    const void *,            /* Source                                     */
    size_t                   /* Number of bytes to copy                    */
    );

extern int VPP_Create (      /* To create a node process on a pe           */
    PEn ,                    /* The target processing element              */
    PROC *,                  /* The identifier of the created node process */
    char *                   /* The file name of the node load module      */
    );

extern int VPP_StartNodes (  /* To start node processes asynchronously     */
    PEn *,                   /* The ids. of the target processors          */
    int,                     /* The number of target processors            */
    PROC *,                  /* The uniq ids. of the created process       */
    int,                     /* The The number of created processes        */
    char *                   /* The file name of the node load module      */
    );

extern int VPP_NodesReady (  /* To synchronize newly created nodes         */
    PROC *,                  /* The uniq ids. of the created process       */
    int                      /* The The number of created processes        */
    );

extern PEn *VPP_GetPeList (  /* To get the list of the processing elements */
    int *                    /* The number of elements of the list         */
    );

extern PROC VPP_MyProc (     /* To get the uniq identifier of the node     */
    void                     /* NO ARGUMENTS                               */
    ); 

extern PEn VPP_MyPe (        /* To get the local processing element number */
    void                     /* NO ARGUMENTS                               */
    );

extern int VPP_Terminate (   /* To stop an active node process             */ 
    PROC                     /* The identifier of the node to stop         */
    );
                         
extern int  VPP_Wait (       /* To wait for the end of a node process      */
    PROC                     /* The identifier of the node to wait for     */
    );    

extern void VPP_FreeNodeList (/* To cleanup the list of node processes     */
    void                     /* NO ARGUMENTS                               */
    );
            
extern void VPP_Abort (       /* To stop everything in panic mode !        */
    void                     /* NO ARGUMENTS                               */
    );
            
extern void VPP_SetBarrier ( /* To attach a group of node to the barrier   */
    PROC *,                  /* The list of nodes in the group             */
    int                      /* The number of entries in the list          */
    );
            
extern void VPP_Barrier (    /* To wait until the last node enter this call*/
    void                     /* NO ARGUMENTS                               */
    );

extern int  VPP_SemPost (    /* To post a extern semaphore                 */
    PROC ,                   /* The remote process                         */
    int                      /* The semaphore id                           */
    );

extern int  VPP_SemWait (    /* To wait for a extern semaphore             */
    PROC ,                   /* The remote process                         */
    int                      /* The semaphore id                           */
    );

extern int VPP_Read (        /* To read datas from a remote process address*/
    PROC ,                   /* The remote process                         */
    ADDRP ,                  /* The remote address to read from            */
    ADDRP ,                  /* The local  address to write to             */
    size_t                   /* The number of bytes to read                */
    );

extern int VPP_Write (       /* To write datas to a remote process address */
    PROC ,                   /* The remote process                         */
    ADDRP ,                  /* The remote address to write to             */
    ADDRP ,                  /* The local  address to read from            */
    size_t                   /* The number of bytes to write               */
    );

extern int VPP_NbWrite (     /* To write datas without waiting  for        */
    PROC ,                   /* The remote process                         */
    ADDRP ,                  /* The remote address to write to             */
    ADDRP ,                  /* The local  address to read from            */
    size_t                   /* The number of bytes to write               */
    );

extern DRWD *VPP_StartWrite( /* To write datas without waiting  for        */
    PROC ,                   /* The remote process                         */
    ADDRP ,                  /* The remote address to write to             */
    ADDRP ,                  /* The local  address to read from            */
    size_t                   /* The number of bytes to write               */
    );

extern int VPP_WriteDone   ( /* To wait until a write is done              */
    DRWD *                   /* The write key retruned by VPP_StartWrite   */
    );

extern DRRD *VPP_StartRead ( /* To read  datas without waiting  for        */
    PROC ,                   /* The remote process                         */
    ADDRP ,                  /* The remote address to read from            */
    ADDRP ,                  /* The local  address to store                */
    size_t                   /* The number of bytes to read                */
    );

extern int VPP_ReadDone    ( /* To wait until a read  is done              */
    DRWD *                   /* The write key retruned by VPP_StartRead    */
    );

extern TMSG *VPP_Send (      /* To push on queue a message to transmit     */
    PROC ,                   /* The receiver identifier                    */
    int ,                    /* The type of the message to send            */ 
    ADDRP ,                  /* The addresse in memory of the message      */
    size_t                   /* The number of bytes to send                */
    );

extern TMSG *VPP_SendAck (   /* To push on queue a message to transmit     */
    PROC ,                   /* The receiver identifier                    */
    int ,                    /* The type of the message to send            */
    ADDRP ,                  /* The addresse in memory of the message      */
    size_t                   /* The number of bytes to send                */
    );

extern int VPP_SendSync (    /* To push on queue a message to transmit     */
    PROC ,                   /* The receiver identifier                    */
    int ,                    /* The type of the message to send            */
    ADDRP ,                  /* The addresse in memory of the message      */
    size_t                   /* The number of bytes to send                */
    );

extern int VPP_SendProbe (   /* To check if a send is completed            */
    TMSG *                   /* The message reference retruned by VPP_Send */
    );

extern int VPP_SendDone (    /* To wait until a message is sent            */
    TMSG *                   /* The message reference retruned by VPP_Send */
    );

extern TMSG *VPP_Recv (      /* To push on the request queue a data buffer */ 
    PROC,                    /* The sender we are waiting for a message    */
    int,                     /* The type of message attached to the request*/
    ADDRP,                   /* An address in memory to store the message  */
    size_t                   /* The size of the storage buffer in bytes    */
    );

extern int VPP_RecvInfo (    /* To test is a message has been recieved     */
    int,                     /* Blocking condition (TRUE or FALSE)         */
    PROC ,                   /* The sender identifier mask                 */
    PROC ,                   /* The sender identifier                      */
    int ,                    /* The type mask of the message to wait for   */
    int ,                    /* The type of the message to wait for        */
    PROC *,                  /* The sender identifier                      */
    int *,                   /* The type of the received message           */
    size_t *                 /* The size in bytes of the stored message    */
    );

extern int VPP_RecvDone (    /* Wait until a message is completly recieved */
    TMSG *,                  /* The request reference returned by VPP_recv */ 
    PROC *,                  /* The sender identifier                      */
    int *,                   /* The type of the received message           */
    size_t *                 /* The size in bytes of the stored message    */
    );

extern int VPP_Probe (       /* To test is a message has been recieved     */
    int,                     /* Blocking condition (TRUE or FALSE)         */
    PROC,                    /* The sender identifier                      */
    int                      /* The type of the message to wait for        */
    );
            
extern void VPP_NextMsg (    /* To wait for any new message                */
    void                     /* NO ARGUMENTS                               */
    );

extern int VPP_Init (        /* To initialize  MPLIB package and start     */
    int                      /* State of the node (MASTER or SLAVE mode)   */ 
    );

extern int VPP_Release (     /* To stop the usage of the package           */
    void                     /* NO ARGUMENTS                               */
    );

extern double VPP_Second (   /* To have wall clock time in seconds         */
    void                     /* NO ARGUMENTS                               */
    );


/***************************************************************************/
/**            WARNING : following uncompletly tested functions           **/
/**                      NOT TO BE USED BY END-USERS                      **/
/***************************************************************************/

extern int VPP_OpenLog (     /* To open and initialise evtns log file      */
    void                     /* NO ARGUMENTS                               */
    );

extern void VPP_DefEvt (     /* To define a new event to trace             */
    char *name,              /* the event user given name                  */
    int  type,               /* the specific event type                    */
    int  precond_nbr,        /* the number of pre conditions events        */
    int  postcond_nbr,       /* the number of post conditions events       */
    int  *preconditions,     /* the list  of pre conditions events         */
    int  *postconditions,    /* the list  of post conditions events        */
    int  *key                /* the event uniq identifier                  */
    );

extern void VPP_EvtLog (     /* To store the trace of a given event        */
    int   evt_key,           /* the event uniq identifier                  */
    int   evt_flag,          /* The event user flag                        */
    int   evt_info0,         /* Specific info for one occurence of event   */
    int   evt_info1,         /* Specific info for one occurence of event   */
    int   evt_info2          /* Specific info for one occurence of event   */
    );

extern void VPP_CloseLog (   /* To close the events log file               */
    void                     /* NO ARGUMENTS                               */
    );

extern int VPP_AddGrpMember (/* To add the current process to a group      */
    int group_id             /* The target group                           */
    );

extern int VPP_DelGrpMember (/* To remove the current process from a group */
    int group_id             /* The target group                           */
    );

extern int VPP_SetGroup (    /* To set the current process group context   */
    int group_id             /* The target group                           */
    );

extern PROC *VPP_GetGroup (  /* To get the processes list of current group */
    int *                    /* The number of entries in the list          */
    );

