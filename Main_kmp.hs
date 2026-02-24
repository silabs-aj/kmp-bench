{-# LANGUAGE BangPatterns #-} 
module Main where

import Data.Char (isDigit)
import Data.List (find, partition, isPrefixOf)
import Criterion.Main
import qualified Data.ByteString as BS
import qualified Data.ByteString.Char8 as B8
import qualified Data.ByteString.Lazy.Char8 as BL8
import qualified Data.Vector.Unboxed as U
import qualified Data.Vector.Unboxed.Mutable as M
import Data.Char (isSpace, toUpper)
import Data.Word (Word8)
import System.Environment (getArgs)
import Control.DeepSeq (NFData(..))
import Control.Monad (when)

import qualified Data.ByteString.Lazy as BL
import qualified Codec.Compression.GZip as GZip
import System.FilePath (takeExtension)

import Debug.Trace

data RegionSpec
  = ROIAll
  | ROIRange { roiName :: !BS.ByteString, roiStart1 :: !Int, roiLen :: !Int }

normalizeDNAChar :: Char -> Char
normalizeDNAChar c =
  case toUpper c of
    'A' -> 'A'; 'C' -> 'C'; 'G' -> 'G'; 'T' -> 'T'; 'N' -> 'N'
    _   -> 'N'

parseROIRange :: String -> Either String RegionSpec
parseROIRange s =
  case parseSliceSpec s of
    Left e -> Left e
    Right (Slice nm s1 len) -> Right (ROIRange nm s1 len)

applyROI :: RegionSpec -> [Contig] -> [Contig]
applyROI ROIAll cs = cs
applyROI (ROIRange nm s1 len) cs =
  case find (\c -> cname c == nm) cs of
    Nothing -> []  -- contig not found; you may want to 'fail' instead
    Just c  ->
      let start0 = max 0 (s1 - 1)
          bs'    = BS.take len (BS.drop start0 (cbs c))
      in [ Contig (cname c) bs' (toVecBS bs') (coff c + start0) ]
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

-- Input handling

-- Segment argument:
--   * "ACGT..."  -> literal segment (cleaned/uppercased)
--   * "@path.fa" -> read first sequence from FASTA file at path.fa
--
readSegmentArg :: String -> IO BS.ByteString
readSegmentArg s
  | '@':rest <- s = readSegFromFASTA rest
  | otherwise     = pure (cleanDNA (B8.pack s))

data Slice = Slice  -- contig and 1-based coordinates
  { sContig :: !BS.ByteString
  , sStart1 :: !Int
  , sLen    :: !Int
  }

readSegFromFASTA :: String -> IO BS.ByteString
readSegFromFASTA spec = do
  let (fp, more) = break (== ':') spec
  xs <- readFASTA fp                       -- [(name, seqBS)]
  case more of
    "" -> pure (snd (head xs))             -- whole first contig (cleaned in readFASTA)
    ':' : rs ->
      case parseSliceSpec rs of
        Left e -> fail ("segment slice parse error: " ++ e)
        Right (Slice nm start1 len) ->
          case find (\(n,_) -> n == nm) xs of
            Nothing -> fail ("contig not found in " ++ fp ++ ": " ++ B8.unpack nm)
            Just (_, seqBS) ->
              let s0   = max 0 (start1 - 1)
                  seg  = BS.take len (BS.drop s0 (cleanDNA seqBS))
              in pure seg

parseSliceSpec :: String -> Either String Slice
parseSliceSpec s =
  -- Expect: contig:start+len  or contig:start-end
  case break (== ':') s of
    (contigStr, ':' : rest) ->
      let contig = B8.pack contigStr
      in case break (`elem` "+-") rest of
           (startStr, op:lenEndStr)
             | all isDigit startStr ->
               let start1 = read startStr
               in case op of
                    '+' | all isDigit lenEndStr ->
                          Right (Slice contig start1 (read lenEndStr))
                    '-' | all isDigit lenEndStr ->
                          let end1 = read lenEndStr
                          in Right (Slice contig start1 (max 0 (end1 - start1 + 1)))
                    _ -> Left "need '+' length or '-' end after start"
           _ -> Left "expected start+len or start-end after contig:"
    _ -> Left "expected contig:start+len or contig:start-end"


readFASTA :: FilePath -> IO [(BS.ByteString, BS.ByteString)]
readFASTA fp = do
  lbs0 <- BL.readFile fp
  let isGz = takeExtension fp == ".gz" || BL.take 2 lbs0 == BL.pack [0x1f,0x8b]
      lbs  = if isGz then GZip.decompress lbs0 else lbs0
  let xs  = parseFASTA (BL.toStrict lbs)   -- reuse your existing strict parser
  when (null xs) $
    fail "FASTA parser: no sequences found"
  pure xs
--------------------------------------------------------------------------------
-- Read only the requested contig and slice (1-based start, fixed len).
-- Works on .fa and .fa.gz; returns a strict ByteString of the slice.
readFastaSlice :: FilePath -> BS.ByteString -> Int -> Int -> IO BS.ByteString
readFastaSlice fp nm start1 len = do
  lbs0 <- BL.readFile fp
  let isGz = takeExtension fp == ".gz" || BL.take 2 lbs0 == BL.pack [0x1f,0x8b]
      lbs  = if isGz then GZip.decompress lbs0 else lbs0  -- still lazy
  let needDrop0 = max 0 (start1 - 1)  -- how many bases to skip before collecting
  let go :: [BL.ByteString] -> Bool -> Int -> Int -> [BS.ByteString] -> IO BS.ByteString
      go [] _ _ takeN acc = pure (BS.concat (reverse acc))   -- truncated if takeN>0
      go (ln:rest) inTarget dropN takeN acc
        | BL8.null ln = go rest inTarget dropN takeN acc
        | BL8.head ln == '>' =
            let name = BL.toStrict (BL8.takeWhile (not . isSpace) (BL.tail ln))
            in go rest (name == nm) dropN takeN acc
        | not inTarget = go rest inTarget dropN takeN acc
        | otherwise = do
            -- sequence line: normalize, then drop/take relative to ROI
            let strictLine = BL.toStrict ln
                seqLine    = B8.filter (/= '\r') strictLine
                normLine   = B8.map normalizeDNAChar seqLine
                lineLen    = BS.length normLine

                -- apply pending drop (skip bases before ROI start)
                dropHere   = min dropN lineLen
                afterDrop  = if dropN > 0 then BS.drop dropHere normLine else normLine
                dropN'     = dropN - dropHere

                -- collect up to remaining takeN
                takeHere   = min takeN (BS.length afterDrop)
                chunk      = BS.take takeHere afterDrop
                takeN'     = takeN - takeHere
                acc'       = if takeHere > 0 then chunk : acc else acc
            if takeN' == 0
               then pure (BS.concat (reverse acc'))
               else go rest inTarget dropN' takeN' acc'
  go (BL8.lines lbs) False needDrop0 len []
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
    n = trace (show "U length" ++ show (U.length txt) ++ show "\n") U.length txt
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
  , coff  :: !Int               -- 0-based offset within original contig
  }

data Env = Env
  { contigs   :: ![Contig]
  , needleBS  :: !BS.ByteString
  , needleVec :: !(U.Vector Word8)
  , needleLPS :: !(U.Vector Int)
  }

-- Synthetic fallback when no files are provided.
-- ~25–30 MB contig for quick local runs; adjust replicate to taste.
syntheticLibrary :: IO [Contig]
syntheticLibrary = do
  let unit = B8.pack "ACGTACGTACGTACGTACGTNNNNACGTACGTACGTACGTACGTACGTACGTAC\n"
      hay  = BS.concat (replicate 400000 unit)
      nm   = B8.pack "chrSynthetic"
  pure [ Contig nm hay (toVecBS hay) 0 ]

kmpAllContigs :: Env -> [(BS.ByteString, Int)]
kmpAllContigs env =
  concatMap per (contigs env)
  where
    per c =
      let psRel = kmpSearchAll (needleVec env) (needleLPS env) (cvec c)
      in map (\p -> (cname c, p + coff c)) psRel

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

-- Load library contigs from FASTA and precompute vectors.
loadLibrary :: FilePath -> IO [Contig]
loadLibrary fp = do
    xs <- readFASTA fp
    pure [ Contig nm seqBS (toVecBS seqBS) 0 | (nm, seqBS) <- xs ]
-------------------------------------------------------------------------------
loadLibraryROI :: FilePath -> RegionSpec -> IO [Contig]
loadLibraryROI _ ROIAll = fail "ROIAll is not a concrete region"
loadLibraryROI fp (ROIRange nm s1 l) = do
  slice <- readFastaSlice fp nm s1 l
  when (BS.null slice) $
    fail ("ROI slice is empty; check contig name and coordinates: " ++ B8.unpack nm)
  -- coff = 0-based absolute offset of this slice within the contig
  pure [ Contig nm slice (toVecBS slice) (max 0 (s1 - 1)) ]

-- change setupEnv signature and body
setupEnv :: Maybe FilePath -> Maybe String -> Maybe RegionSpec -> IO Env
setupEnv mLib mSeg mROI = do
--  conts0 <- maybe syntheticLibrary loadLibrary mLib
--  let conts = maybe conts0 (`applyROI` conts0) mROI
    conts0 <- case (mLib, mROI) of
              (Just lib, Just roi@(ROIRange _ _ _)) -> loadLibraryROI lib roi
              (Just lib, _                        ) -> loadLibrary lib
              (Nothing , _                        ) -> syntheticLibrary
    let conts = conts0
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
           [lib, seg] -> setupEnv (Just lib) (Just seg) Nothing
           [seg]      -> setupEnv Nothing (Just seg) Nothing
           []         -> setupEnv Nothing Nothing Nothing
           _          -> fail "Usage: find [<library.fasta>] <segment|@segment.fasta>"
  let matches = kmpAllContigs env   -- 0-based
  mapM_ (\(nm, p) -> putStrLn (B8.unpack nm ++ "\t" ++ show p)) matches
  putStrLn $ "# total matches: " ++ show (length matches)



--------------------------------------------------------------------------------

--------------------------------------------------------------------------------
-- Criterion benchmark
-- Usage:
--   dna-kmp-bench                 -- synthetic lib, default segment
--   dna-kmp-bench <lib.fa> <seg>  -- real FASTA and segment literal or @segment.fa
--------------------------------------------------------------------------------

main :: IO ()
main = do
  args <- getArgs
  let (opts, positional) = partition ("--" `isPrefixOf`) args
      mROI = case [ drop (length "--roi=") o | o <- opts, "--roi=" `isPrefixOf` o ] of
               (s:_) -> either (error . ("--roi parse error: " ++)) Just (parseROIRange s)
               []    -> Nothing
  case positional of
    ("find":rest) -> runFindWithROI mROI rest
    [lib, seg]    -> setupEnv (Just lib) (Just seg) mROI >>= runBench
    [seg]         -> setupEnv Nothing (Just seg) mROI      >>= runBench
    []            -> setupEnv Nothing Nothing mROI         >>= runBench
    _             -> fail "Usage:\n  dna-kmp-bench [--roi contig:start+len] [<library.fa> <segment|@segment.fa>]\n  dna-kmp-bench find [--roi contig:start+len] [<library.fa>] <segment|@segment.fa>"

runBench :: Env -> IO ()
runBench env =
  defaultMain
    [ bgroup "DNA exact match (positions, overlapping)"
      [ bench "KMP (all positions)" $ nf kmpAllContigs env
      , bench "breakSubstring (overlap)" $ nf bsAllContigs env
      , bench "naive (O(n·m))" $ nf naiveAllContigs env
      ]
    ]
runFindWithROI :: Maybe RegionSpec -> [String] -> IO ()
runFindWithROI mROI args = do
  env <- case args of
           [lib, seg] -> setupEnv (Just lib) (Just seg) mROI
           [seg]      -> setupEnv Nothing (Just seg) mROI
           []         -> setupEnv Nothing Nothing mROI
           _          -> fail "Usage: find [--roi contig:start+len] [<library.fasta>] <segment|@segment.fasta>"
  let matches = kmpAllContigs env
  mapM_ (\(nm, pAbs) -> putStrLn (B8.unpack nm ++ "\t" ++ show pAbs)) matches
  putStrLn $ "# total matches: " ++ show (length matches)



