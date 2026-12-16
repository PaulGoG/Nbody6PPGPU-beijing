      subroutine exchange_tlist(I,J,STEP,DTK)
*
*
*     Exchange I and J index in NXTLST
*     --------------------------------------------------------
*
      include 'params.h'
      include 'mpi_base.h'
      include 'tlist.h'
      REAL*8 STEP(NMAX),DTK(64)
      INTEGER I,J,LI,LJ,L,LL,LDI,LDJ,NOLD,NNEW,L1,L2

*     Get I and J step levels
      LI = k_step(STEP(I),DTK)
      LJ = k_step(STEP(J),DTK)

*     --07/08/14 16:49-lwang-debug--------------------------------------*
***** Note:------------------------------------------------------------**
*     if(rank.eq.0)print*,'exchange I',I,'J',J,'IK',LI,'JK',LJ,' STEPS',
*    &    STEP(I),STEP(J),' NLSTDELAY ',
*    &    NLSTDELAY(1:MIN(NLSTDELAY(1)+1,10))
*     --07/08/14 16:49-lwang-end----------------------------------------*

*     Within one level the order of the indices has no meaning and there
*     is nothing to do, unless one of the two stands in NXTLST and the
*     other waits in the delay list (a body started in this block): the
*     two places are then exchanged. Left as they were, the new body took
*     the place of the other in the block being integrated, for a step of
*     zero length (stop in REGCOR_GPU).
      IF(LI.EQ.LJ) THEN
         LDI = 0
         LDJ = 0
         DO L = 2, NLSTDELAY(1)+1
            IF(NLSTDELAY(L).EQ.I) LDI = L
            IF(NLSTDELAY(L).EQ.J) LDJ = L
         END DO
         IF((LDI.EQ.0).EQV.(LDJ.EQ.0)) RETURN
         IF(LDI.EQ.0) THEN
            NOLD = I
            NNEW = J
            NLSTDELAY(LDJ) = I
         ELSE
            NOLD = J
            NNEW = I
            NLSTDELAY(LDI) = J
         END IF
         IF(LI.EQ.-1) THEN
            L1 = NXTLIMIT + 1
            L2 = NXTLIMIT + NGHOSTS
         ELSE
            L1 = NDTK(LI+1) + 1
            L2 = NDTK(LI)
            IF(LI.LT.NDTMIN.OR.LI.GT.NDTMAX) L2 = 0
         END IF
         DO L = L1, L2
            IF(NXTLST(L).EQ.NOLD) THEN
               NXTLST(L) = NNEW
               RETURN
            END IF
         END DO
         if(rank.eq.0)
     &   write(6,*) 'exc Error: Index ',NOLD,' not found in level ',
     &        LI,'! STEP ',STEP(NOLD)
         call flush(6)
         call abort()
      END IF

*     Check ghost
      IF(LI.EQ.-1) THEN
         IF(NGHOSTS.GT.0) THEN
            L = NXTLIMIT + 1
 11         IF(NXTLST(L).EQ.I) THEN
               NXTLST(L) =  J
               GO TO 30
            ELSE
               L = L + 1
               IF(L-NXTLIMIT.LE.NGHOSTS) GO TO 11
            END IF
         END IF
         IF(NLSTDELAY(1).GT.0) GO TO 12
         if(rank.eq.0)
     &  write(6,*) 'Error: No ghost particle I',I,'STEP',STEP(I)
         call flush(6)
         call abort()
      ELSE
         LL = NDTK(LI+1)+1
*       An absent or empty level holds no index: the position after its
*       end belongs to the next level, where a match is the wrong entry.
         IF(LI.LT.NDTMIN.OR.LI.GT.NDTMAX.OR.LL.GT.NDTK(LI)) THEN
            IF(NLSTDELAY(1).GT.0) GO TO 12
            if(rank.eq.0)
     &      write(6,*) 'exc Error: Index ',I,' not in NXTLST, level ',
     &           LI,'! STEP ',STEP(I)
            call flush(6)
            call abort()
         END IF
 1       IF(NXTLST(LL).EQ.I) THEN
            NXTLST(LL) = J
            GO TO 30
         ELSE
            IF(LL.LT.NDTK(LI)) THEN
               LL = LL + 1
               GO TO 1
            ELSE
               IF(NLSTDELAY(1).GT.0) GO TO 12
           if(rank.eq.0)
     &     write(6,*) 'exc Error: Index ',I,' not found in step level ',
     &              LI,'! STEP ',STEP(I)
               call flush(6)
               call abort()
            END IF
         END IF
      END IF

*     Search delay list
 12   DO L = 2, NLSTDELAY(1)+1
         IF(NLSTDELAY(L).EQ.I) THEN
            NLSTDELAY(L) = J
            GO TO 30
         END IF
      END DO
      if(rank.eq.0)
     &write(6,*) 'Error: No delay particle I',I,'STEP',STEP(I)
      call flush(6)
      call abort()

*     Check ghost
 30   IF(LJ.EQ.-1) THEN
         IF(NGHOSTS.GT.0) THEN
            L = NXTLIMIT + 1
 21         IF(NXTLST(L).EQ.J) THEN
               NXTLST(L) =  I
               RETURN
            ELSE
               L = L + 1
               IF(L-NXTLIMIT.LE.NGHOSTS) GO TO 21
            END IF
         END IF
         IF(NLSTDELAY(1).GT.0) GO TO 22
         if(rank.eq.0)
     &   write(6,*) 'Error: No ghost particle J',J,'STEP',STEP(J)
         call flush(6)
         call abort()
      ELSE
         LL = NDTK(LJ+1)+1
*       An absent or empty level holds no index: the position after its
*       end belongs to the next level, where a match is the wrong entry.
         IF(LJ.LT.NDTMIN.OR.LJ.GT.NDTMAX.OR.LL.GT.NDTK(LJ)) THEN
            IF(NLSTDELAY(1).GT.0) GO TO 22
            if(rank.eq.0)
     &      write(6,*) 'exc2 Error: Index ',J,' not in NXTLST, level ',
     &           LJ,'! STEP ',STEP(J)
            call flush(6)
            call abort()
         END IF
 2       IF(NXTLST(LL).EQ.J) THEN
            NXTLST(LL) = I
            RETURN
         ELSE
            IF(LL.LT.NDTK(LJ)) THEN
               LL = LL + 1
               GO TO 2
            ELSE
               IF(NLSTDELAY(1).GT.0) GO TO 22
               if(rank.eq.0)
     &    write(6,*) 'exc2 Error: Index ',J,' not found in step level ',
     &              LJ,'! STEP ',STEP(J)
               call flush(6)
               call abort()
            END IF
         END IF
      END IF

 22   DO L = 2, NLSTDELAY(1)+1
         IF(NLSTDELAY(L).EQ.J) THEN
            NLSTDELAY(L) = I
            RETURN
         END IF
      END DO

      if(rank.eq.0)
     &write(6,*) 'Error: No delay particle J',J,'STEP',STEP(J)
      call flush(6)
      call abort()

      RETURN

      END
