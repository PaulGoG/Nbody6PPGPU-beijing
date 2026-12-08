      SUBROUTINE GWHAND(IPAIR,KIND,KLAD,FLAD)
*
*
*       Hand-off record of a compact KS pair.
*       -------------------------------------
*
*       One line on unit 47 (gwhand.47) with the state of the pair, for
*       a waveform model that takes over from the N-body integration:
*       at the coalescence test (KIND = 1 from KSINT, 2 from UNPERT) and
*       at the frequencies of GWLADD (KIND = 3 from KSINT, 4 from UNPERT;
*       KLAD is the rung, FLAD its frequency in Hz; both zero otherwise).
*       N-body units; the time is TIME + TOFF.
*
*       Fields: KIND, KLAD, time, names and types of I1, I2 and the c.m.,
*       masses of I1 and I2; position and velocity of I1 with respect to
*       I2 from U0 and UDOT (as RESOLV forms them); a (negative for a
*       hyperbolic pair), e, the separation from U0 and R(IPAIR); for the
*       c.m.: T0 + TOFF, X0, X0DOT, the acceleration 2 F and the jerk
*       6 FDOT at T0; the number of perturbers, GAMMA and KSLOW of the
*       pair; the nearest body of the perturber list, or of the neighbour
*       list of the c.m. when the pair has no perturber (list used: 1 or
*       2, none: 0; its name, mass and distance from the c.m., from the
*       positions as stored, not predicted to the time of the record);
*       FLAD. KSINT writes no record from a step backwards in time
*       (KSPERI, KSMOD).
*
      INCLUDE 'common6.h'
      REAL*8  GHU(4),GHV(4),GHA(3,4),GHQ(3),GHQD(3),FLAD
*
*
      IF (rank.NE.0) RETURN
*       No record from a KSINT call that steps backwards (KSPERI, KSMOD).
      IF (KGWBCK.EQ.1) RETURN
*
      I1 = 2*IPAIR - 1
      I2 = I1 + 1
      I = N + IPAIR
*
*       Relative state from the regularized variables.
      GHR = 0.0D0
      GHTD2 = 0.0D0
      DO 1 K = 1,4
          GHU(K) = U0(K,IPAIR)
          GHV(K) = UDOT(K,IPAIR)
          GHR = GHR + GHU(K)**2
          GHTD2 = GHTD2 + 2.0D0*GHU(K)*GHV(K)
    1 CONTINUE
      CALL MATRIX(GHU,GHA)
      DO 3 J = 1,3
          GHQ(J) = 0.0D0
          GHQD(J) = 0.0D0
          DO 2 K = 1,4
              GHQ(J) = GHQ(J) + GHA(J,K)*GHU(K)
              GHQD(J) = GHQD(J) + 2.0D0*GHA(J,K)*GHV(K)/GHR
    2     CONTINUE
    3 CONTINUE
*
*       Elements as KSINT forms them (zero and one for H = 0).
      IF (H(IPAIR).NE.0.0D0) THEN
          GHSEMI = -0.5D0*BODY(I)/H(IPAIR)
          GHECC2 = (1.0D0 - GHR/GHSEMI)**2 + GHTD2**2/(GHSEMI*BODY(I))
          GHECC = SQRT(MAX(GHECC2,0.0D0))
      ELSE
          GHSEMI = 0.0D0
          GHECC = 1.0D0
      END IF
*
*       Nearest perturber, else nearest neighbour of the c.m.
      LGHP = 1
      JGHL = I1
      NGHN = LIST(1,I1)
      IF (NGHN.EQ.0) THEN
          LGHP = 2
          JGHL = I
          NGHN = LIST(1,I)
      END IF
      JGHP = 0
      GHRP2 = 0.0D0
      DO 6 L = 2,NGHN+1
          J = LIST(L,JGHL)
          GHD2 = (X(1,J) - X(1,I))**2 + (X(2,J) - X(2,I))**2 +
     &           (X(3,J) - X(3,I))**2
          IF (JGHP.EQ.0.OR.GHD2.LT.GHRP2) THEN
              JGHP = J
              GHRP2 = GHD2
          END IF
    6 CONTINUE
      IF (JGHP.GT.0) THEN
          NMGHP = NAME(JGHP)
          GHMP = BODY(JGHP)
          GHRP = SQRT(GHRP2)
      ELSE
          LGHP = 0
          NMGHP = 0
          GHMP = 0.0D0
          GHRP = 0.0D0
      END IF
*
      WRITE (47,10)  KIND, KLAD, TIME+TOFF, NAME(I1), NAME(I2), NAME(I),
     &               KSTAR(I1), KSTAR(I2), KSTAR(I), BODY(I1), BODY(I2),
     &               (GHQ(K),K=1,3), (GHQD(K),K=1,3), GHSEMI, GHECC,
     &               GHR, R(IPAIR), T0(I)+TOFF, (X0(K,I),K=1,3),
     &               (X0DOT(K,I),K=1,3), (2.0D0*F(K,I),K=1,3),
     &               (6.0D0*FDOT(K,I),K=1,3), LIST(1,I1), GAMMA(IPAIR),
     &               KSLOW(IPAIR), LGHP, NMGHP, GHMP, GHRP, FLAD
   10 FORMAT (2I3,1P,E25.16E3,0P,3I10,3I4,1P,25E25.16E3,0P,I6,1P,
     &        E25.16E3,0P,2I4,I10,1P,3E25.16E3)
      CALL FLUSH(47)
*
      RETURN
*
      END
*
*
      SUBROUTINE GWLADD(IPAIR,KUNP)
*
*
*       Frequency ladder of the hand-off records.
*       -----------------------------------------
*
*       Rungs: f22 = 2 f_orb = 1e-4, 1e-3, 1e-2, 0.1, 1 and 10 Hz. A bound
*       compact pair gets a record (GWHAND) at the first check at which
*       it stands on more rungs than GWLAD(IPAIR) counts: one record, of
*       the highest rung reached, also when several were passed at once. GWLAD is zero
*       for a new pair (KSINIT, KSIN2), moves with the pair (REMOVE,
*       REMOVE_KS) and is not in the common dump: after a restart, and
*       after a new regularization, the present rung is written again.
*       KUNP = 0 from KSINT, 1 from UNPERT.
*
      INCLUDE 'common6.h'
      REAL*8  GHLAD(6)
      SAVE  GHLAD
      DATA  GHLAD /1.0D-04,1.0D-03,1.0D-02,1.0D-01,1.0D0,1.0D+01/
*
*
      IF (H(IPAIR).GE.0.0D0) RETURN
*       No rung is counted during a step backwards (KSPERI, KSMOD).
      IF (KGWBCK.EQ.1) RETURN
*
      I = N + IPAIR
      GHSEMI = -0.5D0*BODY(I)/H(IPAIR)
*       f22 in Hz (TSTAR is in Myr of 3.15e13 s, as UNITS defines it).
      GHF22 = SQRT(BODY(I)/GHSEMI**3)/(0.5D0*TWOPI*TSTAR*3.15D+13)
      KL = 0
      DO 1 K = 1,6
          IF (GHF22.GE.GHLAD(K)) KL = K
    1 CONTINUE
*
      IF (KL.GT.NINT(GWLAD(IPAIR))) THEN
          CALL GWHAND(IPAIR,3+KUNP,KL,GHLAD(KL))
          GWLAD(IPAIR) = KL
      END IF
*
      RETURN
*
      END
