{-# LANGUAGE BangPatterns #-}
module Main where

import Criterion.Main
import qualified Data.ByteString as BS
import qualified Data.ByteString.Char8 as B8
import qualified Data.Vector.Unboxed as U
import qualified Data.Vector.Unboxed.Mutable as M
import Data.Char (isSpace, toUpper)
import Data.Word (Word8)
import System.Environment (getArgs)
import Control.DeepSeq (NFData(..))
import Control.Monad (when)

--------------------------------------------------------------------------------
-- Utilities

-- Generate an Unboxed vector from a ByteString without creating an intermediate list.
toVecBS :: BS.ByteString -> U.Vector Word8
toVecBS bs = U.generate (BS.length bs) (BS.index bs)

-- Keep only DNA letters and uppercase them (ACGTN)
cleanDNA :: BS.ByteString -> BS.ByteString
cleanDNA =
  B8.map toUpper . B8.filter isDNA
  where
    isDNA c = c `elem` ("ACGTNacgtn" :: String)

--------------------------------------------------------------------------------
-- FASTA parsing (minimal, header = name up to first whitespace)
-- Returns [(contigName, sequence)] with sequence cleaned & uppercased.
parseFASTA :: BS.ByteString -> [(BS.ByteString, BS.ByteString)]
parseFASTA raw = go (B8.lines raw) [] Nothing BS.empty
  where
    flush acc mname seqAcc =
      case mname of
        Nothing -> acc
        Just nm -> (nm, seqAcc) : acc

    go [] acc mname seqAcc =
      reverse (flush acc mname (cleanDNA seqAcc))
    go (ln:rest) acc mname seqAcc
      | B8.null ln = go rest acc mname seqAcc
      | B8.head ln == '>' =
          let name   = B8.takeWhile (not . isSpace) (B8.tail ln)
              acc'   = flush acc mname (cleanDNA seqAcc)
          in go rest acc' (Just name) BS.empty
      | otherwise =
          go rest acc mname (seqAcc <> ln)

readFASTA :: FilePath -> IO [(BS.ByteString, BS.ByteString)]
readFASTA fp = do
  bs <- BS.readFile fp
  let xs = parseFASTA bs
  when (null xs) $
    fail "FASTA parser: no sequences found"
  pure xs

--------------------------------------------------------------------------------
-- KMP (Knuth–Morris–Pratt) for Word8 vectors

-- Build the LPS (longest proper prefix which is also a suffix) table.
buildLPS :: U.Vector Word8 -> U.Vector Int
buildLPS pat = U.create $ do
  let m = U.length pat
  lps <- M.replicate m 0
  let loop !len !i
        | i >= m = pure lps
        | pat U.! i == pat U.! len = do
            M.write lps i (len + 1)
            loop (len + 1) (i + 1)
        | len /= 0 = do
            len' <- M.read lps (len - 1)
            loop len' i
        | otherwise = do
            M.write lps i 0
            loop 0 (i + 1)
  if m <= 1 then pure lps else loop 0 1

-- Return ALL match positions (0-based, overlapping) of pat in txt.
kmpSearchAll :: U.Vector Word8 -> U.Vector Int -> U.Vector Word8 -> [Int]
kmpSearchAll pat lps txt
  | m == 0    = [0 .. n]  -- conventional behavior
  | otherwise = go 0 0 []
  where
    n = U.length txt
    m = U.length pat
    go !i !j acc
      | i >= n = reverse acc
      | txt U.! i == pat U.! j =
          if j == m - 1
             then go (i + 1) (lps U.! j) ((i - m + 1) : acc)  -- match
             else go (i + 1) (j + 1) acc
      | j /= 0  = go i (lps U.! (j - 1)) acc
      | otherwise = go (i + 1) 0 acc

--------------------------------------------------------------------------------
-- Baselines

-- Overlapping matches using breakSubstring (simple, but may be slower).
bsAllMatchesOverlap :: BS.ByteString -> BS.ByteString -> [Int]
bsAllMatchesOverlap needle hay
  | BS.null needle = [0 .. BS.length hay]
  | BS.length needle > BS.length hay = []
  | otherwise = go 0 hay []
  where
    go !off !rest acc =
      case BS.breakSubstring needle rest of
        (pre, suf)
          | BS.null suf -> reverse acc
          | otherwise   ->
              let pos  = off + BS.length pre
                  rest' = BS.drop 1 suf  -- allow overlapping matches
              in go (pos + 1) rest' (pos : acc)

-- Naïve O(n·m) overlapping matcher over ByteString.
naiveAllMatches :: BS.ByteString -> BS.ByteString -> [Int]
naiveAllMatches needle hay
  | BS.null needle = [0 .. BS.length hay]
  | BS.length needle > BS.length hay = []
  | otherwise =
      let n = BS.length needle
          limit = BS.length hay - n
      in [ i
         | i <- [0 .. limit]
         , BS.take n (BS.drop i hay) == needle
         ]

--------------------------------------------------------------------------------
-- Types & combined search across contigs

data Contig = Contig
  { cname :: !BS.ByteString
  , cbs   :: !BS.ByteString
  , cvec  :: !(U.Vector Word8)
  }

data Env = Env
  { contigs   :: ![Contig]
  , needleBS  :: !BS.ByteString
  , needleVec :: !(U.Vector Word8)
  , needleLPS :: !(U.Vector Int)
  }

-- KMP across all contigs, returning (contigName, pos) pairs, 0-based.
kmpAllContigs :: Env -> [(BS.ByteString, Int)]
kmpAllContigs env =
  concatMap per (contigs env)
  where
    per c =
      let ps = kmpSearchAll (needleVec env) (needleLPS env) (cvec c)
      in map (\p -> (cname c, p)) ps

-- Baseline: breakSubstring across contigs (overlapping).
bsAllContigs :: Env -> [(BS.ByteString, Int)]
bsAllContigs env =
  concatMap per (contigs env)
  where
    per c =
      map (\p -> (cname c, p)) (bsAllMatchesOverlap (needleBS env) (cbs c))

-- Baseline: naïve.
naiveAllContigs :: Env -> [(BS.ByteString, Int)]
naiveAllContigs env =
  concatMap per (contigs env)
  where
    per c =
      map (\p -> (cname c, p)) (naiveAllMatches (needleBS env) (cbs c))

--------------------------------------------------------------------------------
-- Input handling

-- Segment argument:
--   * "ACGT..."  -> literal segment (cleaned/uppercased)
--   * "@path.fa" -> read first sequence from FASTA file at path.fa
readSegmentArg :: String -> IO BS.ByteString
readSegmentArg arg@('@':path) = do
  xs <- readFASTA path
  let (_, seg) = head xs
  pure seg
readSegmentArg lit = pure (cleanDNA (B8.pack lit))

-- Load library contigs from FASTA and precompute vectors.
loadLibrary :: FilePath -> IO [Contig]
loadLibrary fp = do
  xs <- readFASTA fp
  pure [ Contig nm seqBS (toVecBS seqBS) | (nm, seqBS) <- xs ]

-- Synthetic fallback when no files are provided.
syntheticLibrary :: IO [Contig]
syntheticLibrary = do
  -- ~25–30 MB contig for quick local runs; adjust replicate to taste.
  let unit = B8.pack "ACGTACGTACGTACGTACGTNNNNACGTACGTACGTACGTACGTACGTACGTAC\n"
      hay  = BS.concat (replicate 400000 unit)
      nm   = B8.pack "chrSynthetic"
  pure [Contig nm hay (toVecBS hay)]

setupEnv :: Maybe FilePath -> Maybe String -> IO Env
setupEnv mLib mSeg = do
  conts <- maybe syntheticLibrary loadLibrary mLib
  seg   <- maybe (pure (B8.pack "ACGTACGTAC")) readSegmentArg mSeg
  let seg' = cleanDNA seg
      pv   = toVecBS seg'
      lps  = buildLPS pv
  when (BS.null seg') $ fail "Segment is empty after cleaning."
  pure Env { contigs   = conts
           , needleBS  = seg'
           , needleVec = pv
           , needleLPS = lps
           }

--------------------------------------------------------------------------------
-- A small "find" mode that prints matches (positions for each contig)
-- Usage: dna-kmp-bench find <library.fasta> <segment|@segment.fasta>

runFind :: [String] -> IO ()
runFind args = do
  env <- case args of
           [lib, seg] -> setupEnv (Just lib) (Just seg)
           [seg]      -> setupEnv Nothing (Just seg)
           []         -> setupEnv Nothing Nothing
           _          -> fail "Usage: find [<library.fasta>] <segment|@segment.fasta>"
  let matches = kmpAllContigs env   -- 0-based
  mapM_ (\(nm, p) -> putStrLn (B8.unpack nm ++ "\t" ++ show p)) matches
  putStrLn $ "# total matches: " ++ show (length matches)

--------------------------------------------------------------------------------
-- Criterion benchmark
-- Usage:
--   dna-kmp-bench                 -- synthetic lib, default segment
--   dna-kmp-bench <lib.fa> <seg>  -- real FASTA and segment literal or @segment.fa

main :: IO ()
main = do
  args <- getArgs
  case args of
    ("find":rest) -> runFind rest
    [lib, seg]    -> do
      env <- setupEnv (Just lib) (Just seg)
      runBench env
    [seg]         -> do
      env <- setupEnv Nothing (Just seg)
      runBench env
    []            -> do
      env <- setupEnv Nothing Nothing
      runBench env
    _             -> fail "Usage:\n  dna-kmp-bench [<library.fasta> <segment|@segment.fasta>]\n  dna-kmp-bench find [<library.fasta>] <segment|@segment.fasta>"

runBench :: Env -> IO ()
runBench env =
  defaultMain
    [ bgroup "DNA exact match (positions, overlapping)"
      [ bench "KMP (all positions)" $ nf kmpAllContigs env
      , bench "breakSubstring (overlap)" $ nf bsAllContigs env
      , bench "naive (O(n·m))" $ nf naiveAllContigs env
      ]
    ]
