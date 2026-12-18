-- What boxed-Double allocation can this machine do at all?
--
-- The matmul arms that run through F.Array allocate ~1.4 kB of garbage per
-- multiply-add, so the question "is the boxed path allocation-bandwidth bound?"
-- needs the machine's own boxed-churn ceiling: a loop that allocates boxed
-- Doubles and cons cells, retains nothing, and does no arithmetic worth
-- counting. Compare its GB/s against the GB/s the boxed matmul arms achieve.
--
-- build: ghc -O2 -rtsopts probe-alloc.hs -o probe-alloc
-- run:   ./probe-alloc 50000000 +RTS -T -RTS
module Main where

import Control.Exception (evaluate)
import Data.List (foldl')
import GHC.Clock (getMonotonicTimeNSec)
import GHC.Stats (RTSStats (..), getRTSStats, getRTSStatsEnabled)
import System.Environment (getArgs)
import Text.Printf (printf)

{-# NOINLINE sumList #-}
sumList :: [Double] -> Double
sumList = foldl' (+) 0

-- | A lazy list of boxed 'Double's: one cons cell and one boxed 'Double' per
-- element, freed as it is consumed. This is the shape the boxed matrix kernels
-- pay for, without any of their indexing work.
{-# NOINLINE mkList #-}
mkList :: Int -> [Double]
mkList n = [fromIntegral i * 0.5 | i <- [0 .. n]]

-- | Same, but each element is reached through a two-element index list, which
-- is how a rank-two boxed array read is spelled.
{-# NOINLINE indexPairs #-}
indexPairs :: Int -> Double
indexPairs n = go 0 0
  where
    go !k !acc
      | k >= n = acc
      | otherwise =
          let ij = [k `mod` 64, k `div` 64]
           in go (k + 1) (acc + fromIntegral (head ij))

timed :: String -> Int -> IO Double -> IO ()
timed label elems act = do
  s0 <- getRTSStats
  t0 <- getMonotonicTimeNSec
  r <- act
  t1 <- getMonotonicTimeNSec
  s1 <- getRTSStats
  let b = fromIntegral (allocated_bytes s1 - allocated_bytes s0) :: Double
      secs = fromIntegral (t1 - t0) / 1e9 :: Double
      e = fromIntegral elems :: Double
  printf
    "%s elems=%d result=%.1f secs=%.4f gbytes=%.3f gbytes_per_s=%.3f bytes_per_elem=%.1f\n"
    label
    elems
    r
    secs
    (b / 1e9)
    (b / 1e9 / secs)
    (b / e)

main :: IO ()
main = do
  args <- getArgs
  let elems = case args of
        (a : _) -> read a :: Int
        [] -> 50000000
  enabled <- getRTSStatsEnabled
  if not enabled
    then putStrLn "run with +RTS -T -RTS"
    else do
      _ <- evaluate (sumList (mkList 1000))
      _ <- evaluate (indexPairs 1000)
      timed "list " elems (evaluate (sumList (mkList elems)))
      timed "index" elems (evaluate (indexPairs elems))
      s <- getRTSStats
      printf
        "total gc_time_s=%.4f mut_time_s=%.4f\n"
        (fromIntegral (gc_cpu_ns s) / 1e9 :: Double)
        (fromIntegral (mutator_cpu_ns s) / 1e9 :: Double)
