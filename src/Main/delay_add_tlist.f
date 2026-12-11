      subroutine delay_add_tlist(T0,STEP,DTK)
*
*
*     Add particle in NXTLST due to T0+STEP
*
      include 'params.h'
      include 'tlist.h'
      REAL*8 STEP(NMAX),DTK(64),T0(NMAX),TNEXT
      INTEGER L,J,K
      
      IF(NLSTDELAY(1).EQ.0) RETURN
*       The next block time is the earliest due time of every body, the
*       delayed ones included. The first body of NXTLST alone does not
*       give it when the bodies due first wait in the delay list: a
*       chain termination at a block time puts them there (KSREG moves
*       the first singles, CHTERM starts the perturbers anew), and the
*       bodies started at that block time were then added to its block,
*       for a step of zero length.
      TNEXT = 1.0D+30
      IF (NXTLIMIT.GT.0) TNEXT = T0(NXTLST(1)) + DTK(NDTMAX)
      DO K = 2,NLSTDELAY(1)+1
         J = NLSTDELAY(K)
         TNEXT = MIN(TNEXT,T0(J)+STEP(J))
      END DO
      L = 2
 1    J = NLSTDELAY(L)
      IF(T0(J)+STEP(J).LE.TNEXT) THEN
*     --07/15/14 23:23-lwang-debug--------------------------------------*
***** Note:------------------------------------------------------------**
c$$$         print*,'DELAY ADD',J,'STEP',STEP(J),'T0',T0(J),'TIME',TIME,
c$$$     &        'TMIN',T0(NXTLST(1))+ DTK(NDTMAX),
c$$$     &        'CURRENT LIST',NLSTDELAY(1:NLSTDELAY(1)+1)
*     --07/15/14 23:23-lwang-end----------------------------------------*
         call add_tlist(J,STEP,DTK)
         IF(L.LT.NLSTDELAY(1)+1) THEN
            NLSTDELAY(L) = NLSTDELAY(NLSTDELAY(1)+1)
            NLSTDELAY(1) = NLSTDELAY(1) - 1
            GO TO 1
         ELSE
            NLSTDELAY(1) = NLSTDELAY(1) - 1
         END IF
      ELSE
         L = L + 1
         IF(L.LE.NLSTDELAY(1)+1) GO TO 1
      END IF

      RETURN

      END
