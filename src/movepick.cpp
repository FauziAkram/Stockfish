/*
  Stockfish, a UCI chess playing engine derived from Glaurung 2.1
  Copyright (C) 2004-2026 The Stockfish developers (see AUTHORS file)

  Stockfish is free software: you can redistribute it and/or modify
  it under the terms of the GNU General Public License as published by
  the Free Software Foundation, either version 3 of the License, or
  (at your option) any later version.

  Stockfish is distributed in the hope that it will be useful,
  but WITHOUT ANY WARRANTY; without even the implied warranty of
  MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
  GNU General Public License for more details.

  You should have received a copy of the GNU General Public License
  along with this program.  If not, see <http://www.gnu.org/licenses/>.
*/

#include "movepick.h"

#include <cassert>
#include <cstdlib>
#include <cstring>  // IWYU pragma: keep
#include <limits>

#include "bitboard.h"
#include "misc.h"
#include "position.h"

namespace Stockfish {

enum Stages : i8 {
    TT,
    INIT_FIRST_STAGE,

    GOOD_CAPTURE,
    GOOD_QUIET,
    BAD_MOVES,

    QSEARCH,

    EVASION,

    PROBCUT,
};

namespace {

#ifdef USE_AVX512
// Sorts up to 16 moves.
struct MoveSorter {
    static constexpr int MAX_ELEMENTS = 16;

    // Set the uninitialized move values to INT_MIN, so that they sort less than any other move
    __m512i sortedValues = _mm512_set1_epi32(std::numeric_limits<int>::min());
    __m512i sortedMoves  = _mm512_setzero_si512();

    void insert(const ExtMove& m) {
        const __m512i move  = _mm512_set1_epi32(m.raw());
        const __m512i value = _mm512_set1_epi32(m.value);

        assert(m.value > std::numeric_limits<int>::min());
        const u16 below = _mm512_cmplt_epi32_mask(sortedValues, value);

        // min picks the new score at the insertion point and the previous lane's score after it.
        const __m512i predecessors = _mm512_alignr_epi32(sortedValues, value, 15);
        sortedValues = _mm512_mask_min_epi32(sortedValues, below, value, predecessors);
        sortedMoves  = _mm512_mask_expand_epi32(move, _kadd_mask16(below, -1), sortedMoves);
    }

    void write_sorted(ExtMove* moves, isize count) const {
        static_assert(sizeof(ExtMove) == 8);
        assert(count <= MAX_ELEMENTS);

        // Because values and moves are stored separately, we need to reassemble the ExtMoves
        auto write = [&](int offset, const __m512i indices) {
            const isize storeCount = count - offset;

            if (storeCount > 0)
            {
                const __m512i extMoves =
                  _mm512_permutex2var_epi32(sortedMoves, indices, sortedValues);
                _mm512_mask_storeu_epi64(moves + offset, (1 << storeCount) - 1, extMoves);
            }
        };

        write(0, _mm512_setr_epi32(0, 16, 1, 17, 2, 18, 3, 19, 4, 20, 5, 21, 6, 22, 7, 23));
        write(8, _mm512_setr_epi32(8, 24, 9, 25, 10, 26, 11, 27, 12, 28, 13, 29, 14, 30, 15, 31));
    }
};
#elif defined(__GNUC__) && (defined(USE_SSE2) || defined(USE_NEON))
struct MoveSorter {
    static constexpr int MAX_ELEMENTS = 32;

    #ifdef USE_AVX2
    typedef int Vec __attribute__((vector_size(32)));
    #else
    typedef int Vec __attribute__((vector_size(16)));
    #endif
    static constexpr int LANES = sizeof(Vec) / sizeof(int);

    int     values[MAX_ELEMENTS];
    ExtMove moves[MAX_ELEMENTS];

    MoveSorter() {
        for (int& v : values)
            v = std::numeric_limits<int>::min();
    }

    template<int N>
    void write_ranked(ExtMove* dst, int n) const {
        constexpr int CHUNKS = N / LANES;
        Vec           vals[CHUNKS], index[CHUNKS];

        for (int k = 0; k < CHUNKS; ++k)
        {
            std::memcpy(&vals[k], values + k * LANES, sizeof(Vec));
            for (int l = 0; l < LANES; ++l)
                index[k][l] = k * LANES + l;
        }

        for (int i = 0; i < n; ++i)
        {
            const int v     = values[i];
            Vec       above = {};

            assert(v > std::numeric_limits<int>::min());
            for (int k = 0; k < CHUNKS; ++k)
                above -= Vec(vals[k] > v + Vec(index[k] < i));

            int rank = 0;
            for (int l = 0; l < LANES; ++l)
                rank += above[l];

            dst[rank] = moves[i];
        }
    }

    void write_sorted(ExtMove* dst, isize count) {
        assert(count <= MAX_ELEMENTS);

        if (count < MAX_ELEMENTS)
            values[count] = std::numeric_limits<int>::min();

        if (count <= 8)
            write_ranked<8>(dst, int(count));
        else if (count <= 16)
            write_ranked<16>(dst, int(count));
        else
            write_ranked<32>(dst, int(count));
    }
};
#endif


// Sort moves in descending order up to and including a given limit.
// The order of moves smaller than the limit is left unspecified.
void partial_insertion_sort(ExtMove* begin, ExtMove* end, int limit) {

    if (end - begin <= 1)
        return;

    ExtMove *sortedEnd = begin, *p = begin;

#ifdef USE_AVX512
    MoveSorter sorter;
    for (; p < end; ++p)
        if (p->value >= limit)
        {
            if (sortedEnd - begin >= MoveSorter::MAX_ELEMENTS)  // sorter full
                break;

            sorter.insert(*p);
            *p = *sortedEnd++;
        }
    sorter.write_sorted(begin, sortedEnd - begin);
    // Use scalar implementation for any remaining elements
#elif defined(__GNUC__) && (defined(USE_SSE2) || defined(USE_NEON))
    MoveSorter sorter;
    isize      count = 0;
    for (; p < end && count < MoveSorter::MAX_ELEMENTS; ++p)
    {
        const bool keep = p->value >= limit;

        sorter.values[count] = p->value;
        sorter.moves[count]  = *p;

        *p = p[(begin + count - p) & -isize(keep)];
        count += keep;
    }
    sorter.write_sorted(begin, count);
    sortedEnd = begin + count;
#endif

    for (; p < end; ++p)
        if (p->value >= limit)
        {
            ExtMove tmp = *p, *q;
            *p          = *sortedEnd;
            for (q = sortedEnd++; q != begin && *(q - 1) < tmp; --q)
                *q = *(q - 1);
            *q = tmp;
        }
}

constexpr int goodQuietThreshold = -14000;

}  // namespace


// Constructors of the MovePicker class. As arguments, we pass information
// to decide which class of moves to emit, to help sorting the (presumably)
// good moves first, and how important move ordering is at the current node.

// MovePicker constructor for the main search and for the quiescence search
MovePicker::MovePicker(const Position&              p,
                       Move                         ttm,
                       Depth                        d,
                       const ButterflyHistory*      mh,
                       const LowPlyHistory*         lph,
                       const CapturePieceToHistory* cph,
                       const PieceToHistory**       ch,
                       const SharedHistories*       sh,
                       int                          pl) :
    pos(p),
    mainHistory(mh),
    lowPlyHistory(lph),
    captureHistory(cph),
    continuationHistory(ch),
    sharedHistory(sh),
    ttMove(ttm),
    depth(d),
    ply(pl) {

    first_stage = pos.checkers() ? EVASION : depth > 0 ? GOOD_CAPTURE : QSEARCH;

    dbg_hit_on(first_stage == GOOD_CAPTURE, 0);
    dbg_hit_on(first_stage == QSEARCH, 1);
    dbg_hit_on(first_stage == EVASION, 2);

    const bool hasTT   = bool(ttm);
    const bool ttLegal = hasTT && pos.legal(ttm);
    dbg_hit_on(hasTT, 3);
    if (hasTT)
        dbg_hit_on(ttLegal, 4);
    if (first_stage == QSEARCH && ttLegal)
        dbg_hit_on(!pos.capture_stage(ttm), 5);

    stage = ttLegal ? TT : INIT_FIRST_STAGE;
}

// MovePicker constructor for ProbCut: we generate captures with Static Exchange
// Evaluation (SEE) greater than or equal to the given threshold.
MovePicker::MovePicker(const Position& p, Move ttm, int th, const CapturePieceToHistory* cph) :
    pos(p),
    captureHistory(cph),
    ttMove(ttm),
    threshold(th) {

    assert(!pos.checkers());

    first_stage = PROBCUT;
    const bool ttCapLegal = ttm && pos.capture_stage(ttm) && pos.legal(ttm);
    dbg_hit_on(ttCapLegal, 6);
    dbg_mean_of(threshold, 22);
    dbg_extremes_of(threshold, 22);
    stage = ttCapLegal ? TT : INIT_FIRST_STAGE;
}

// Assigns a numerical value to each move in a list, used for sorting.
// Captures are ordered by Most Valuable Victim (MVV), preferring captures
// with a good history. Quiet moves are ordered using the history tables.
template<GenType Type>
ExtMove* MovePicker::generate_and_score() {

    static_assert(Type == CAPTURES || Type == QUIETS || Type == EVASIONS, "Wrong type");

    const Color us = pos.side_to_move();

    [[maybe_unused]] Bitboard threatByLesser[KING + 1];
    if constexpr (Type == QUIETS)
    {
        threatByLesser[PAWN]   = 0;
        threatByLesser[KNIGHT] = threatByLesser[BISHOP] = pos.threats_by(PAWN);
        threatByLesser[ROOK] =
          pos.threats_by(KNIGHT) | pos.threats_by(BISHOP) | threatByLesser[KNIGHT];
        threatByLesser[QUEEN] = pos.threats_by(ROOK) | threatByLesser[ROOK];
        threatByLesser[KING]  = 0;
    }

    const MoveList<Type> ml(pos);  // move generation

    [[maybe_unused]] const Bitboard threats =
      Type == CAPTURES && ml.size() ? pos.threats_by(ALL_PIECES) : 0;

    const auto* mainHist = Type != CAPTURES ? &(*mainHistory)[us] : nullptr;
    const auto* pawnHist = Type == QUIETS ? &sharedHistory->pawn_entry(pos) : nullptr;
    const auto* ch0      = Type != CAPTURES ? continuationHistory[0] : nullptr;
    const auto* ch1      = Type == QUIETS ? continuationHistory[1] : nullptr;
    const auto* ch2      = Type == QUIETS ? continuationHistory[2] : nullptr;
    const auto* ch3      = Type == QUIETS ? continuationHistory[3] : nullptr;
    const auto* ch5      = Type == QUIETS ? continuationHistory[5] : nullptr;
    const auto* lph =
      Type == QUIETS && ply < LOW_PLY_HISTORY_SIZE ? &(*lowPlyHistory)[ply] : nullptr;

    ExtMove* it = cur;
    for (const Move move : ml)
    {
        ExtMove& m = *it++;
        m          = move;

        const Square    from          = m.from_sq();
        const Square    to            = m.to_sq();
        const Piece     pc            = pos.moved_piece(m);
        const PieceType pt            = type_of(pc);
        const Piece     capturedPiece = pos.piece_on(to);

        if constexpr (Type == CAPTURES)
        {
            const int capHist = capture_entry(*captureHistory, pos, move, threats);
            const int capVal  = 7 * PieceValue[capturedPiece];
            const int capHistOther =
              (*captureHistory)[pc][to][!bool(threats & to)][type_of(capturedPiece)];
            const int capHistDiff = std::abs(capHist - capHistOther);
            m.value               = capHist + capVal;

            dbg_hit_on(bool(threats & to), 22);
            dbg_hit_on(capturedPiece == NO_PIECE, 23);
            dbg_mean_of(capHist, 1);
            dbg_stdev_of(capHist, 1);
            dbg_extremes_of(capHist, 1);
            dbg_mean_of(capVal, 2);
            dbg_stdev_of(capVal, 2);
            dbg_extremes_of(capVal, 2);
            dbg_mean_of(m.value, 3);
            dbg_stdev_of(m.value, 3);
            dbg_extremes_of(m.value, 3);
            dbg_mean_of(capHistDiff, 25);
            dbg_extremes_of(capHistDiff, 25);
            dbg_correl_of(capVal, capHist, 10);
        }

        else if constexpr (Type == QUIETS)
        {
            // Use a local accumulator to eliminate redundant stores to m.value

            // histories
            const int mainScore = 2 * (*mainHist)[m.raw()];
            const int pawnScore = 2 * (*pawnHist)[pc][to];
            const int ch0Score  = (*ch0)[pc][to];
            const int ch1Score  = (*ch1)[pc][to];
            const int ch2Score  = (*ch2)[pc][to];
            const int ch3Score  = (*ch3)[pc][to];
            const int ch5Score  = (*ch5)[pc][to];

            // penalty for moving to a square threatened by a lesser piece
            // or bonus for escaping an attack by a lesser piece.
            const bool escThreat   = bool(threatByLesser[pt] & from);
            const bool dstThreat   = bool(threatByLesser[pt] & to);
            const int  v           = 20 * (escThreat - dstThreat);
            const int  threatScore = PieceValue[pt] * v;

            const int lphScore = lph ? 8 * (*lph)[m.raw()] / (1 + ply) : 0;

            // bonus for checks
            const bool isDirectCheck = bool(pos.check_squares(pt) & to);
            const bool isGoodCheck   = isDirectCheck && pos.see_ge(m, -75);
            const int  chkScore      = isGoodCheck ? 16384 : 0;

            const int value = mainScore + pawnScore + ch0Score + ch1Score + ch2Score + ch3Score
                            + ch5Score + threatScore + lphScore + chkScore;

            m.value = value;

            dbg_hit_on(ch5Score != -553, 14);
            dbg_hit_on(bool(lph), 24);
            dbg_hit_on(escThreat, 25);
            dbg_hit_on(dstThreat, 26);
            dbg_hit_on(isDirectCheck, 27);
            if (isDirectCheck)
            {
                dbg_hit_on(isGoodCheck, 28);
                dbg_hit_on(pos.see_ge(m, 0), 29);
            }
            dbg_hit_on((value > goodQuietThreshold) != ((value - threatScore) > goodQuietThreshold),
                       30);

            dbg_mean_of(mainScore, 6);
            dbg_stdev_of(mainScore, 6);
            dbg_extremes_of(mainScore, 6);
            dbg_mean_of(pawnScore, 7);
            dbg_stdev_of(pawnScore, 7);
            dbg_extremes_of(pawnScore, 7);
            dbg_mean_of(ch0Score, 8);
            dbg_stdev_of(ch0Score, 8);
            dbg_extremes_of(ch0Score, 8);
            dbg_mean_of(ch1Score, 9);
            dbg_stdev_of(ch1Score, 9);
            dbg_extremes_of(ch1Score, 9);
            dbg_mean_of(ch2Score, 10);
            dbg_stdev_of(ch2Score, 10);
            dbg_extremes_of(ch2Score, 10);
            dbg_mean_of(ch3Score, 11);
            dbg_stdev_of(ch3Score, 11);
            dbg_extremes_of(ch3Score, 11);
            dbg_mean_of(ch5Score, 12);
            dbg_stdev_of(ch5Score, 12);
            dbg_extremes_of(ch5Score, 12);
            dbg_mean_of(threatScore, 13);
            dbg_stdev_of(threatScore, 13);
            dbg_extremes_of(threatScore, 13);
            if (lph)
            {
                dbg_mean_of(lphScore, 14);
                dbg_stdev_of(lphScore, 14);
                dbg_extremes_of(lphScore, 14);
                dbg_correl_of(value - lphScore, lphScore, 8);
            }
            dbg_mean_of(value, 15);
            dbg_stdev_of(value, 15);
            dbg_extremes_of(value, 15);

            dbg_correl_of(value - ch0Score, ch0Score, 0);
            dbg_correl_of(value - ch1Score, ch1Score, 1);
            dbg_correl_of(value - ch2Score, ch2Score, 2);
            dbg_correl_of(value - ch3Score, ch3Score, 3);
            dbg_correl_of(value - ch5Score, ch5Score, 4);
            dbg_correl_of(value - mainScore, mainScore, 5);
            dbg_correl_of(value - pawnScore, pawnScore, 6);
            dbg_correl_of(value - threatScore, threatScore, 7);
            dbg_correl_of(value - chkScore, chkScore, 9);
        }

        else  // Type == EVASIONS
        {
            const bool isCapStage = pos.capture_stage(m);
            dbg_hit_on(isCapStage, 31);
            if (isCapStage)
                m.value = PieceValue[capturedPiece] + (1 << 28);
            else
            {
                const int mh = (*mainHist)[m.raw()];
                const int c0 = (*ch0)[pc][to];
                m.value      = mh + c0;

                dbg_mean_of(mh, 20);
                dbg_stdev_of(mh, 20);
                dbg_extremes_of(mh, 20);
                dbg_mean_of(c0, 21);
                dbg_stdev_of(c0, 21);
                dbg_extremes_of(c0, 21);
                dbg_correl_of(mh, c0, 11);
            }
        }
    }

    const isize count = it - cur;
    if constexpr (Type == CAPTURES)
    {
        if (first_stage == GOOD_CAPTURE)
        {
            dbg_mean_of(count, 0);
            dbg_extremes_of(count, 0);
        }
        else if (first_stage == QSEARCH)
        {
            dbg_mean_of(count, 23);
            dbg_extremes_of(count, 23);
        }
        else  // PROBCUT
        {
            dbg_mean_of(count, 24);
            dbg_extremes_of(count, 24);
        }
    }
    else if constexpr (Type == QUIETS)
    {
        dbg_mean_of(count, 5);
        dbg_extremes_of(count, 5);
    }
    else  // Type == EVASIONS
    {
        dbg_mean_of(count, 19);
        dbg_extremes_of(count, 19);
    }

    return it;
}

// Returns the next move satisfying a predicate function.
// This never returns the TT move, as it was emitted before.
template<typename Pred>
Move MovePicker::select(Pred filter) {

    for (; cur < endCur; ++cur)
        if (*cur != ttMove && filter())
            return *cur++;

    return Move::none();
}

// This is the most important method of the MovePicker class. We emit one
// new legal move on every call until there are no more moves left,
// picking the move with the highest score from a list of generated moves.
Move MovePicker::next_move() {

dispatch:
    switch (stage)
    {

    case TT :
        if (first_stage == PROBCUT)
            dbg_hit_on(pos.see_ge(ttMove, threshold), 7);
        stage = INIT_FIRST_STAGE;
        return ttMove;

    case INIT_FIRST_STAGE :
        dbg_hit_on(true, 8);
        cur = endBadMoves = moves;

        if (first_stage == EVASION)
            endCur = generate_and_score<EVASIONS>();
        else
            endCur = generate_and_score<CAPTURES>();

        partial_insertion_sort(cur, endCur, std::numeric_limits<int>::min());

        stage = first_stage;
        goto dispatch;

    case GOOD_CAPTURE :
        if (Move move = select([&]() {
                const int  margin    = -cur->value / 18;
                const bool seeMargin = pos.see_ge(*cur, margin);
                const bool seeZero   = pos.see_ge(*cur, 0);
                dbg_mean_of(margin, 4);
                dbg_stdev_of(margin, 4);
                dbg_extremes_of(margin, 4);
                dbg_hit_on(seeMargin, 9);
                dbg_hit_on(seeZero, 10);
                dbg_hit_on(seeMargin && !seeZero, 11);
                dbg_hit_on(!seeMargin && seeZero, 12);
                if (seeMargin)
                    return true;
                *endBadMoves++ = *cur;
                return false;
            }))
            return move;

        endBadCaptures = endBadMoves;
        dbg_hit_on(!skipQuiets, 13);

        if (!skipQuiets)
        {
            // initialize quiet moves
            cur    = endBadMoves;
            endCur = generate_and_score<QUIETS>();
            dbg_mean_of(depth, 16);
            dbg_extremes_of(depth, 16);

            partial_insertion_sort(cur, endCur, -3560 * depth);

            stage = GOOD_QUIET;
            [[fallthrough]];

        case GOOD_QUIET :
            if (Move move = select([&]() {
                    const bool isGood = cur->value > goodQuietThreshold;
                    dbg_hit_on(isGood, 15);
                    if (depth <= 3)
                        dbg_hit_on(isGood && cur->value < -3560 * depth, 16);
                    else
                        dbg_hit_on(cur->value >= -3560 * depth && !isGood, 17);
                    if (isGood)
                        return true;
                    *endBadMoves++ = *cur;
                    return false;
                }))
                return move;
        }

        // Prepare the pointers to loop over the bad captures
        cur    = moves;
        endCur = endBadMoves;
        dbg_hit_on(endBadMoves > moves, 18);
        dbg_mean_of(endBadCaptures - moves, 17);
        dbg_extremes_of(endBadCaptures - moves, 17);
        dbg_mean_of(endBadMoves - endBadCaptures, 18);
        dbg_extremes_of(endBadMoves - endBadCaptures, 18);

        stage = BAD_MOVES;
        [[fallthrough]];

    case BAD_MOVES :
    case QSEARCH :
    case EVASION :
    {
        Move m = select([]() { return true; });
        if (stage == BAD_MOVES && m != Move::none())
            dbg_hit_on((cur - 1) >= endBadCaptures, 19);
        return m;
    }

    case PROBCUT :
        return select([&]() {
            const bool pass = pos.see_ge(*cur, threshold);
            dbg_hit_on(pass, 21);
            return pass;
        });

    default :
        assert(false);
        sf_unreachable();
    }
}

void MovePicker::skip_quiet_moves() {
    if (!skipQuiets)
        dbg_hit_on(stage == GOOD_QUIET || stage == BAD_MOVES, 20);
    skipQuiets = true;
    if (stage == BAD_MOVES || stage == GOOD_QUIET)
        endCur = endBadMoves = endBadCaptures;  // discards current-stage and bad quiet moves
}

}  // namespace Stockfish
