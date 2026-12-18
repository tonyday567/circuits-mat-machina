{-# OPTIONS_GHC -Wno-unrecognised-pragmas #-}

{-# HLINT ignore "Use sum" #-}

-- | Machine observation for circuits-mat.
--
-- Baseline measurements for the mat refactor: contraction cost and
-- agreement with numhask-array's fused dot product.
module Main (main) where

import Circuit.Mat (Mat (..), runMat)
import Circuit.Mat.NumHask.Array (F (..), finF, fromF)
import Circuit.Mat.Machina.Baseline (measureN)
import NumHask.Array.Fixed qualified as F
import NumHask.Array.Shape (fromFin)
import NumHask.Algebra.Additive ()
import NumHask.Algebra.Multiplicative ()
import Prelude

-- | NumHask.Array vectors for the direct dot product.
va, vb :: F.Array '[4] Double
va = fromIntegral <$> F.range @'[4]
vb = fromIntegral <$> F.range @'[4]

-- | Row vector as a @Mat@ with a trivial output object.
rowF :: Mat Double (F 4) ()
rowF = Mat $ \i () -> F.unsafeIndex va [fromFin (fromF i)]

-- | Column vector as a @Mat@ with a trivial input object.
colF :: Mat Double () (F 4)
colF = Mat $ \() j -> F.unsafeIndex vb [fromFin (fromF j)]

-- | Dot product via circuits-mat composition, summing the diagonal of the
-- outer product.  No trace / 'StarSemiring' is required.
circuitsDot :: Double
circuitsDot = sum [runMat (colF `Comp` rowF) (finF @4 i) (finF @4 i) | i <- [0 .. 3]]

main :: IO ()
main = do
  putStrLn "circuits-mat-machina"
  putStrLn "-- dot product baselines"
  measureN 100 "numhask-array fused dot [4].[4]" (\() -> F.fromScalar (F.dot (foldr (+) 0) (*) va vb)) ()
  measureN 100 "circuits-mat ecomp dot [4].[4]" (\() -> circuitsDot) ()
