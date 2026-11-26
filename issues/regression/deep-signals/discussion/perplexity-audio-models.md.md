<img src="https://r2cdn.perplexity.ai/pplx-full-logo-primary-dark%402x.png" style="height:64px;margin-right:32px"/>

# I want to learn more about how native audio conversational models are built. I understand that most speech to speech models have an underlying LLM, but that's not what I'm asking about. The most interesting example of what I'm after is Block's Dessa model that hasn't even been released yet. But I want to know about the nuts and bolts of such a model, trained without text, but somehow learning conversational fluency. like, what does tokenization look like? is there anything different about the transformer architecture for these models? what does pretraining look like? I want to know all the details, and it would be helpful to contrast this with how a foundation frontier LLM might be trained since that's more familiar

The core recipe is to learn a representation of sound, then train a sequence model to predict how those representations evolve—including across two simultaneous speakers. The sequence model can still be a decoder-only Transformer trained with cross-entropy. What changes substantially is the learned “alphabet,” the separation of linguistic structure from acoustic detail, and the representation of conversational time. Textless systems such as GSLM, AudioLM, and dGSLM demonstrate different parts of this recipe.[^1_1][^1_2][^1_3]

For **Dessa** specifically, there is an important boundary: Block has disclosed its audio-only training claim and demonstrations, but its public project page does not disclose the tokenizer, parameter count, Transformer design, training losses, dataset size, or detailed training schedule. We can explain the mechanisms that make such a model possible, but we cannot honestly reconstruct Dessa’s particular implementation.[^1_4]

## Executive summary

Your question is about a model learning language from acoustic experience—not about attaching speech interfaces to a text-trained LLM. The most useful way to understand that is to separate four problems:

1. Representation learning: discover recurring structure in continuous audio without transcripts.
2. Generative modeling: learn which sequences of those representations constitute plausible speech.
3. Dialogue modeling: learn how one speaker’s behavior depends on the other’s, including timing, silence, overlap, and backchannels.
4. Waveform generation: turn predicted representations into audible speech. Published textless systems often train these components separately rather than as one enormous end-to-end optimization.[^1_2][^1_3][^1_1]

The surprising part is not that Transformers can process audio tokens. Once audio has become discrete symbols, much of the machinery is familiar. The difficult part is constructing symbols that make learning language tractable without discarding the nonlinguistic information that makes conversation natural. AudioLM’s explicit semantic/acoustic hierarchy and Moshi’s semantic-acoustic codec are two particularly informative solutions, although Moshi itself is not textless.[^1_5][^1_2]

## 1. What we actually know about Dessa

Block makes the following claims on its project page:


| Aspect | Public disclosure |
| :-- | :-- |
| Training input | Human conversational audio |
| Initialization | “No text, no pretrained models” |
| Interaction | Full duplex: listens and speaks simultaneously |
| Behavior | Chooses what to say, when to say it, and how to sound |
| Training hardware | One NVIDIA GB200 NVL72 |
| Local inference | MacBook Pro M4 Max or better |
| Data-efficiency claim | Learned language from “hundreds of times fewer words” than LLMs |
| Architecture and objectives | Not specified |

These are company disclosures, not an independently reproducible technical report. In particular, the hardware statement gives neither training duration nor total training compute, and the “fewer words” comparison does not establish matched knowledge, reasoning, or benchmark performance. Block itself presents factual learning efficiency and in-context learning as open research questions.[^1_4]

Also, “no pretrained models” does not tell us whether Block trained its own codec or representation model first and then used it in later stages. Nor does “audio in, audio out” tell us whether the internal representation is discrete, continuous, hierarchical, or something else. The public description leaves those possibilities unresolved.[^1_4]

So below, I will distinguish established mechanisms from illustrative designs, rather than label any of them “Dessa’s architecture.”

## 2. What does tokenization look like without text?

A text tokenizer starts with an already-symbolic object. Characters have stable identities; the spelling of a word remains the same across speakers.

An audio tokenizer must first discover a useful equivalence relation over waveforms. Two recordings can express the same word while differing in pitch, speaker identity, timing, background noise, and pronunciation. Published textless systems address this through learned speech representations and quantization, not by treating waveform samples as if they were word tokens.[^1_1][^1_2]

There are two major kinds of tokenization to understand.

### 2.1 Semantic units: clustering learned speech features

A classic pipeline is:

```text
waveform
   ↓
self-supervised speech encoder
   ↓
one continuous feature vector per short time interval
   ↓
k-means or another quantizer
   ↓
sequence of integer cluster IDs
```

GSLM explicitly uses this construction: it extracts features from speech encoders such as HuBERT and discretizes them with k-means. Its experiments include vocabularies of 50, 100, and 200 units. These are discovered audio categories, not written vocabulary items.[^1_1]

For a feature vector $h_t$, nearest-centroid tokenization is simply

$$
z_t=\arg\min_{k\in\{1,\dots,K\}}\|h_t-c_k\|^2.
$$

The result might look like this illustrative sequence:

```text
17 17 17 92 92 8 8 8 8 41 ...
```

The integer IDs have no intrinsic linguistic meaning. They index clusters of speech representations. Such units can capture phonetic and linguistic regularities, but they are not guaranteed to correspond one-to-one with phonemes, syllables, or words.[^1_3][^1_1]

#### But how is the speech encoder learned without transcripts?

**HuBERT** provides a particularly clear answer:

1. Extract basic acoustic features from unlabeled audio.
2. Cluster those features to obtain a provisional categorical label at each time step.
3. Mask spans of audio features.
4. Train a Transformer to predict the hidden cluster labels from surrounding context.
5. Extract better representations from that Transformer, recluster them, and repeat.[^1_6][^1_3]

A schematic masked-prediction objective is

$$
\mathcal L_{\mathrm{masked}}
=
-\sum_{t\in M}
\log p_\phi\!\left(z_t\mid \widetilde{x}\right),
$$

where $M$ contains masked positions, $\widetilde{x}$ is the masked input, and $z_t$ is a cluster assignment generated from the audio itself.

There is no transcript in this objective. The “labels” are self-generated categories. HuBERT’s key observation is that consistency of those categories can be useful even when their initial phonetic quality is imperfect.[^1_6]

This is the bootstrap: imperfect acoustic categories provide a predictive task; solving that task produces better contextual features; clustering those features produces better categories.

#### Repetition and duration

At a fixed frame rate, a sustained sound may produce the same token several times. GSLM found that removing consecutive duplicates improved its language modeling, hypothesizing that this made more efficient use of limited attention context.[^1_1]

Thus:

```text
17 17 17 92 92 8 8 8 8
```

can become:

```text
units:      17 92 8
durations:   3  2 4
```

This separates “which unit occurs next?” from “how long does it last?” But independently deduplicating two speakers’ streams destroys their simple frame-by-frame alignment. dGSLM addresses that problem through edge-unit and duration objectives while retaining synchronized input streams.[^1_3]

### 2.2 Acoustic tokens: a learned audio compression format

Semantic units help model linguistic structure, but they do not necessarily retain enough information to reconstruct high-quality sound. Neural audio codecs take the complementary approach: learn a compressed representation from which a decoder can reconstruct the audio.[^1_2]

```text
waveform x
   ↓
neural encoder E
   ↓
continuous latent vectors h
   ↓
vector quantization Q
   ↓
discrete codes
   ↓
neural decoder D
   ↓
reconstructed waveform x̂
```

The codebooks and encoder/decoder are learned. Unlike BPE, this tokenizer is itself a substantial neural model with a perceptual reconstruction problem to solve.[^1_5]

A common mechanism is **residual vector quantization**, or RVQ. Rather than choosing one enormous code, it approximates a latent vector through several codebooks:

$$
r_t^{(0)}=h_t,
$$

$$
z_t^{(q)}
=
\arg\min_k
\left\|r_t^{(q-1)}-c_k^{(q)}\right\|^2,
$$

$$
r_t^{(q)}
=
r_t^{(q-1)}-c_{z_t^{(q)}}^{(q)}.
$$

The reconstructed latent is approximately

$$
\widehat h_t=\sum_{q=1}^{Q}c_{z_t^{(q)}}^{(q)}.
$$

Each successive codebook describes what previous codebooks failed to capture. This gives several categorical codes for every audio frame, rather than one token per word-like chunk.[^1_5]

### 2.3 A concrete tokenizer: Mimi

Moshi’s Mimi codec offers a well-documented example:


| Property | Mimi configuration |
| :-- | --: |
| Waveform sampling rate | 24 kHz |
| Latent frame rate | 12.5 Hz |
| Audio duration per frame | 80 ms |
| Quantizers per frame | 8 |
| Entries per codebook | 2,048 |
| Nominal bitrate | 1.1 kbps |

Its encoder uses causal convolutions and Transformer modules; the decoder reverses the compression into waveform audio. The codec is designed for streaming.[^1_5]

So a single frame is not one token but a vector:

$$
\mathbf z_t=
(z_t^{(1)},z_t^{(2)},\dots,z_t^{(8)}).
$$

For one stream, this means 12.5 frame positions per second but 100 codebook selections per second. That distinction matters enormously: an architecture can process 12.5 temporal positions while predicting multiple codes at each position, rather than treating all 100 codes as separate long-context positions.[^1_5]

Mimi also explicitly distills information from a self-supervised WavLM model into its first quantizer, while using additional quantizers for acoustic detail. The semantic/acoustic separation is therefore encouraged through training; it is not an automatic property of arbitrary compression.[^1_5]

### 2.4 Why combine semantic and acoustic tokens?

The two objectives are different:

- A representation optimized for reconstructing sound must preserve voice, recording conditions, and fine acoustic detail.
- A representation useful for predicting language should make longer-range linguistic regularities accessible without requiring the model to solve every acoustic detail first.

AudioLM handles this by using semantic tokens from self-supervised w2v-BERT representations and acoustic tokens from SoundStream. It generates semantic structure first, then coarse acoustics, then fine acoustics.[^1_7][^1_2]

The word “semantic” here is relative. These tokens are more useful for linguistic structure than codec-only tokens; they are not explicit propositions or a hand-designed language of meanings.

## 3. Is the Transformer architecture fundamentally different?

Not necessarily at its core.

A basic textless speech LM can use exactly the familiar autoregressive factorization:

$$
p_\theta(z_{1:T})
=
\prod_{t=1}^{T}
p_\theta(z_t\mid z_{<t}),
$$

with loss

$$
\mathcal L_{\mathrm{AR}}
=
-\sum_t\log p_\theta(z_t\mid z_{<t}).
$$

The tokens now identify audio units rather than text subwords. GSLM demonstrates this directly. Attention, embeddings, feed-forward networks, and categorical output heads remain applicable.[^1_1]

The more substantial architectural changes address three problems: multiple acoustic codes per frame, multiple speakers, and real-time causality.

### 3.1 Hierarchical prediction over time and codebooks

Flattening every codebook into one long sequence is expensive. A useful alternative is:

```text
Large temporal Transformer:
    reasons across the history of audio frames

Small depth Transformer:
    predicts the multiple codes within the next frame
```

Schematically,

$$
h_t=F_\theta(\mathbf z_{<t}),
$$

$$
p(\mathbf z_t\mid \mathbf z_{<t})
=
\prod_{q=1}^{Q}
p_\psi(z_t^{(q)}\mid h_t,z_t^{(<q)}).
$$

The expensive model handles long-range temporal context; the smaller model handles the short within-frame sequence. Moshi uses this temporal/depth construction, with a 32-layer temporal Transformer and a six-layer depth Transformer in its documented configuration.[^1_5]

This is not a new kind of attention so much as a better factorization of the prediction problem.

There are also delayed-codebook strategies that allow several code streams to be predicted in parallel while preserving selected dependencies. These are alternative ways to avoid paying a full large-Transformer step for every acoustic code.[^1_5]

### 3.2 Multiple speaker streams

For full-duplex dialogue, a natural representation is a shared clock with separate channels:

```text
time →       t0        t1        t2        t3

speaker A    speech    speech    speech    silence
speaker B    silence   silence   “yeah”    speech
```

Both speakers may be active at once. Silence remains part of the sequence rather than being deleted. dGSLM represents conversations as two synchronized streams and connects two weight-sharing Transformer towers through cross-attention.[^1_3]

Other architectures can fuse channel embeddings into one temporal model. Moshi uses joint multi-stream modeling to process the user and model audio without requiring a discrete alternating-turn structure.[^1_5]

A schematic joint objective is

$$
\mathcal L
=
-\sum_t
\left[
\log p(a_t\mid H_t)
+
\log p(b_t\mid H_t)
\right],
$$

where $H_t$ includes both streams’ past. This is an illustrative factorization: real models may add within-frame ordering, delays, durations, or codebook-specific dependencies.

The key consequence is that “wait,” “backchannel,” “continue talking,” and “start a response” become possible outcomes of the same ongoing sequence model. There need not be a separate turn-taking controller deciding that an utterance has ended.[^1_3][^1_5]

### 3.3 Causality is an end-to-end constraint

A causal language model does not make a system streaming if its audio encoder needs future audio.

Moshi’s paper explicitly identifies noncausal semantic tokenizers as a problem for real-time generation. Mimi therefore uses causal encoding and decoding and distills information from a noncausal teacher into a causal representation.[^1_5]

The entire path must be considered:

- Encoder lookahead and frame accumulation.
- Temporal model computation.
- Within-frame code generation.
- Decoder buffering.
- Audio playback and transport.

Consequently, “faster than real-time inference” and “low response latency” are different properties: throughput can exceed playback speed while buffering still creates a perceptible delay. Moshi reports both its streaming design and an approximately 200 ms practical latency, rather than relying only on a throughput claim.[^1_5]

## 4. What does pretraining actually look like?

There is no single universal recipe. Here is a technically plausible staged recipe assembled from published systems—not a disclosure of how Dessa was trained.

### Stage A: assemble audio with the right structure

For learning speech continuation, single-speaker recordings can suffice. For learning conversational dynamics, recordings need to preserve interactions: who was speaking, when they paused, and when they overlapped.

dGSLM uses the Fisher telephone corpus, with each conversational participant recorded on a separate channel. This provides aligned observations of both speakers without needing transcripts as the language-model target.[^1_3]

An important distinction: separate audio channels are useful structure, even though they are not linguistic annotations. “No transcripts” does not mean “no structure in the training data.”

### Stage B: learn the representation

Two established approaches are:

- Train a self-supervised speech encoder with masked prediction and clustering.
- Train a neural codec with quantization and perceptual audio-generation objectives.

A system may combine these by distilling the former into the latter.[^1_6][^1_5]

Codec objectives are not necessarily simple waveform mean-squared error. Mimi experiments with reconstruction losses, adversarial losses, and discriminator feature losses; its final reported audio-quality improvements include adversarial-only training, alongside its other representation-learning machinery.[^1_5]

This is a major difference from text tokenization: learning the tokenizer can itself require a serious training program.

### Stage C: tokenize the corpus

Freeze the chosen encoder/quantizer and convert the audio into unit sequences or codebook tensors.

GSLM explicitly separates speech-to-units, unit language modeling, and unit-to-speech generation. dGSLM applies this framework channel by channel before training its dialogue model.[^1_1][^1_3]

This separation makes it possible to train the sequence model on compact categorical data rather than repeatedly processing full waveforms.

### Stage D: pretrain the sequence model from random initialization

Train on the audio-derived sequences with teacher forcing and next-unit prediction. There is no requirement to initialize the weights from a text LLM. GSLM studies precisely this direct unit-based language modeling setting.[^1_1]

For a multi-codebook design, a schematic objective is

$$
\mathcal L
=
-\sum_{t,q}
\lambda_q
\log p_\theta
\left(
z_t^{(q)}
\mid
\mathbf z_{<t},z_t^{(<q)}
\right).
$$

For two speakers, add a channel index and define the permitted cross-channel conditioning. For deduplicated units, add a duration objective. Those design choices determine what the model must learn and where computation is spent. dGSLM’s actual objective combines edge-unit prediction with delayed duration prediction.[^1_3]

### Stage E: learn conversational behavior

A model can learn from joint conversational recordings rather than prompt/answer text pairs. In dGSLM, cross-channel attention is important for synchronizing the streams; removing communication between towers produces poorer gap and overlap behavior.[^1_3]

An illustrative training fragment could contain:

```text
A: [explaining something ...]
B: [silence ... short “mm-hm” ... silence]
A: [continues, laughs]
B: [laughs during A’s laughter]
```

Nothing requires the dataset to carry labels saying “supportive backchannel” or “shared amusement.” The observed acoustic continuation is the training target. The model can learn the dependency through predictive training. dGSLM demonstrates generation of speech, laughter, and overlapping conversational behavior from this kind of setup.[^1_3]

### Stage F: make it an interactive system

At inference, a practical pattern is:

1. Encode the human’s actual incoming audio.
2. Insert it into the user channel.
3. Generate only the model’s outgoing channel.
4. Decode and play that output.
5. Keep incorporating user audio while the model speaks.

Moshi documents this general multi-stream full-duplex approach. Importantly, dGSLM’s ability to generate both sides of plausible conversations did not itself make it an online, real-time assistant.[^1_5]

### Stage G: post-training, if desired

Learning to imitate human conversation is not the same task as learning to be a consistently helpful assistant.

Moshi illustrates the distinction with separate pretraining, dialogue-oriented stages, and instruction fine-tuning—but uses text and synthetic scripts in its recipe, so it is not an example of strictly audio-only post-training. Block does not publicly specify Dessa’s corresponding recipe.[^1_4][^1_5]

An audio-only system could in principle receive audio demonstrations or preferences over spoken responses, but that is a possible design, not something established about Dessa by the public page.

## 5. How can next-audio prediction produce conversational fluency?

Because the audio contains the linguistic sequence as well as its delivery. Removing transcripts does not remove language from the observations.

The learning problem changes from predicting the written continuation of “Would you like…” to predicting acoustic continuations that embody words, prosody, and interlocutor responses. HuBERT learns contextual speech representations; GSLM and AudioLM show that generative models trained on audio-derived units can acquire phonetic, syntactic, and semantic regularities without textual annotations.[^1_2][^1_6][^1_1]

But “fluency” bundles several different achievements:


| Capability | What must be learned |
| :-- | :-- |
| Acoustic fluency | Plausible vocal sound and smooth delivery |
| Lexical/syntactic fluency | Recognizable words and grammatical sequences |
| Interactional fluency | Appropriate gaps, overlaps, backchannels, and timing |
| Semantic coherence | Responses that follow the content |
| Knowledge and reasoning | Facts, inference, consistency, and problem-solving |

These should not be inferred from one another. dGSLM is especially instructive: it produced more naturalistic conversational timing than a cascaded baseline while performing worse on semantic content. The authors explicitly described the training scale as insufficient for deep syntactic and semantic dialogue modeling.[^1_3]

That result is a warning against both extremes:

- Textless models do not merely learn meaningless sounds.
- Humanlike sound and timing do not establish frontier-level understanding.

Block’s demonstrations and statements are interesting evidence of behavior, but its page does not supply the controlled evaluations needed to locate Dessa across all these dimensions.[^1_4]

## 6. Comparison with a familiar frontier-style text LLM

For the text side, Llama 3 is a useful documented reference, rather than assuming undisclosed details of current proprietary frontier systems. Its report describes large-scale autoregressive pretraining and subsequent assistant-oriented post-training.[^1_8]


| Component | Text LLM | From-scratch textless conversational model |
| :-- | :-- | :-- |
| Observations | Written documents and other text sequences | Waveforms, potentially synchronized speaker channels |
| Tokenizer | Segments an existing symbolic representation | Learns an acoustic representation and usually quantizes it |
| Token meaning | Text byte/subword identity | Learned audio category or codec entry |
| Basic generative objective | Next-token prediction | Next-unit or next-code prediction |
| Output organization | Usually one token stream | Potentially several codebooks and speaker streams |
| Time | Usually implicit in the content | Explicit frame timing or predicted durations |
| Rendering | Decode tokens into characters | Neural decoder synthesizes waveform audio |
| Knowledge source | Statements contained in text training data | Statements and regularities contained in audio training data |
| Assistant behavior | Additional post-training | Also requires a distinction between imitation and desired assistant behavior |

The textless column synthesizes GSLM, AudioLM, dGSLM, and the streaming architecture lessons from Moshi; it is not a claim that all systems use every component.[^1_2][^1_1][^1_3][^1_5]

### The crucial asymmetry: text comes pre-abstracted

Written language has already factored away much of the physical realization of speech. An audio model must learn useful abstractions while also dealing with the acoustic variation that writing omits. AudioLM’s two-representation design addresses exactly the tension between long-term structure and waveform fidelity.[^1_2]

This makes “number of tokens” a poor cross-modal measure by itself. A codec token, a semantic speech unit, and a text subword cover different information and time scales.

### Context is measured differently

At Mimi’s 12.5 Hz frame rate, 3,000 temporal positions span four minutes. Moshi’s configuration reports this explicitly. But that does not mean four minutes of audio provide the same quantity or organization of linguistic context as 3,000 text tokens.[^1_5]

Likewise, multiple codebooks increase the number of categorical predictions without necessarily increasing the number of temporal Transformer positions. Sequence length, acoustic bitrate, and prediction count are distinct quantities.

### The data-efficiency claim needs a matched target

Block’s “hundreds of times fewer words” statement is interesting but underdetermined. A convincing comparison would need to specify:

- Training audio hours and estimated spoken-word count.
- Unique data versus repeated training exposure.
- Parameter count and total compute.
- Comparable linguistic, factual, and reasoning evaluations.
- Whether the goal is natural conversation or the broader competence expected of a frontier text model.

Block acknowledges the scope mismatch with a remark about LLMs also learning programming languages; it does not publish a matched evaluation that resolves it.[^1_4]

## 7. A concrete historical example: dGSLM

If you want one paper where the textless conversational mechanism is exposed rather than marketed, dGSLM is unusually useful.

Its documented pipeline is:

1. Train HuBERT on conversational speech.
2. Quantize its features into 500 units at 50 Hz.
3. Represent each conversation as two synchronized unit streams.
4. Train two weight-sharing Transformer towers with cross-attention.
5. Predict changes in units and their durations.
6. Convert generated units into speech with a speaker-conditioned HiFi-GAN decoder.[^1_3]

Some implementation details:


| Component | Reported configuration |
| :-- | :-- |
| Dialogue corpus | Approximately 2,000 hours of Fisher conversations |
| Speech representation | HuBERT, trained through three clustering/prediction iterations |
| Final unit vocabulary | 500 |
| Unit frame rate | 50 Hz |
| Dialogue Transformer | Six layers, eight heads, embedding dimension 512 |
| Cross-attention | Top four layers |
| Training sequence | Up to 6,144 aligned unit pairs, about 123 seconds |
| Duration loss | L1 prediction of unit duration |

[^1_3]

There is also an important provenance caveat: although the dialogue LM was trained without transcript targets, the paper says transcripts were used to extract speech segments for HuBERT and vocoder training. It also used a supervised phone recognizer to select intelligible speakers for vocoder data. Thus it is a foundational textless dialogue example, but not a clean demonstration of “no text-derived supervision anywhere in the entire pipeline.”[^1_3]

That distinction is precisely why terms such as “textless,” “speech-only,” “native audio,” and “no pretrained models” need component-by-component interpretation.

## 8. Where multiple timescales enter the design

There are at least three different forms of hierarchy here:

1. Acoustic analysis: resolving local waveform structure.
2. Representational hierarchy: separating relatively linguistic information from acoustic detail.
3. Computational hierarchy: using a large model across time and a smaller model within frames.

These are related, but not interchangeable. AudioLM explicitly separates semantic and acoustic generation; Mimi combines semantic-acoustic information in a codec; Moshi separates temporal computation from codebook-depth computation.[^1_2][^1_5]

A temporal/depth Transformer is therefore not automatically a model with a distinct slow discourse-planning clock. Its “depth” axis can simply mean multiple codes for the same 80 ms interval.

The architectural question for longer-timescale reasoning is then more specific:

> Which information should remain available at fine temporal resolution, and which should be compressed into slower states that can support longer-range prediction?

The published systems establish useful mechanisms for compression and hierarchy. They do not establish that one particular fixed frame rate, discrete vocabulary, or hierarchy is the final answer.

## 9. Reading path: what each source actually teaches

I would read these in this order, keeping their roles separate:

1. “On Generative Spoken Language Modeling from Raw Audio.” The cleanest introduction to speech-to-units → unit LM → units-to-speech. It makes the relationship to ordinary autoregressive language modeling explicit.[^1_1]
2. “HuBERT: Self-Supervised Speech Representation Learning by Masked Prediction of Hidden Units.” Explains how the alphabet can be bootstrapped from unlabeled audio rather than transcripts.[^1_6]
3. “Generative Spoken Dialogue Language Modeling.” Adds synchronized channels, cross-attention, duration modeling, and conversational timing. Also valuable for its candid semantic limitations.[^1_3]
4. “AudioLM: a Language Modeling Approach to Audio Generation.” Explains why linguistic coherence and high-quality sound benefit from different token representations and hierarchical generation. It is audio-only, but not itself a full-duplex assistant.[^1_7][^1_2]
5. “Moshi: a speech-text foundation model for real-time dialogue.” Read for causal codecs, temporal/depth modeling, multi-stream inference, and latency. Do not treat it as proof of from-scratch textless language learning: it explicitly starts from a text-trained backbone and uses text in its generative hierarchy.[^1_5]

## Conclusion

The most accurate mental model is not “a text LLM with its text removed.” It is a learned acoustic representation feeding a predictive sequence model, plus a learned way to render its predictions back into sound. To become conversational, that model must represent the coupled evolution of speakers on a shared timeline—not just alternating utterances. Published work demonstrates each of those mechanisms.[^1_2][^1_1][^1_3][^1_5]

What remains unknown for Dessa is which representations, objectives, and architectural choices Block used to make that combination work at its demonstrated level. The publicly defensible claim is that Block says it learned from conversation audio without text or pretrained models; the nuts-and-bolts explanation must currently come from the open research lineage, not an invented Dessa blueprint.[^1_4]

<span style="display:none">[^1_10][^1_11][^1_12][^1_13][^1_14][^1_15][^1_16][^1_17][^1_18][^1_19][^1_20][^1_21][^1_22][^1_23][^1_24][^1_25][^1_26][^1_27][^1_28][^1_29][^1_30][^1_31][^1_32][^1_33][^1_34][^1_35][^1_36][^1_37][^1_38][^1_39][^1_40][^1_41][^1_42][^1_43][^1_44][^1_45][^1_46][^1_47][^1_48][^1_49][^1_50][^1_51][^1_52][^1_53][^1_54][^1_55][^1_56][^1_57][^1_58][^1_59][^1_60][^1_9]</span>

<div align="center">⁂</div>

[^1_1]: https://aclanthology.org/2021.tacl-1.79.pdf

[^1_2]: https://arxiv.org/pdf/2209.03143.pdf

[^1_3]: https://arxiv.org/html/2203.16502v2

[^1_4]: https://block.xyz/dessa

[^1_5]: https://arxiv.org/html/2410.00037v2

[^1_6]: https://arxiv.org/abs/2106.07447

[^1_7]: https://research.google/blog/audiolm-a-language-modeling-approach-to-audio-generation/

[^1_8]: https://arxiv.org/abs/2407.21783

[^1_9]: https://americanpsychoanalyst.substack.com/p/the-jensen-huang-alignment-problem

[^1_10]: https://arxiv.org/html/2402.05755

[^1_11]: https://dessaai.app/

[^1_12]: https://www.inferama.com/en/news/block-unveils-dessa-a-native-speech-model-that-processes-audio-without-intermediate-transcription

[^1_13]: https://economictimes.indiatimes.com/ai/ai-insights/jack-dorseys-block-launches-dessa-ai-voice-model-trained-entirely-on-human-conversation/articleshow/135164566.cms

[^1_14]: https://shattered.io/block-dessa-full-duplex-speech-model-no-text-2026/

[^1_15]: https://cellcog.ai/blog/block-dessa/

[^1_16]: https://www.orcarouter.ai/blog/block-dessa-voice-model

[^1_17]: https://aitoolherald.com/articles/block-dessa-speech-model-processes-raw-audio-to-detect-emotions/

[^1_18]: https://www.marktechpost.com/2026/10/29/block-dessa-full-duplex-speech-model/

[^1_19]: https://aixlist.com/hub/block-dessa-speech-to-speech

[^1_20]: https://huggingface.co/blog/01router/what-is-dessa-ai-voice-model

[^1_21]: https://huggingface.co/docs/transformers/model_doc/moshi

[^1_22]: https://huggingface.co/mohammadmahdinouri/spiritlm-base

[^1_23]: https://speechbot.github.io/

[^1_24]: https://www.isca-archive.org/interspeech_2023/park23d_interspeech.html

[^1_25]: https://theses.hal.science/tel-04646644/file/146137_NGUYEN_2024_archivage.pdf

[^1_26]: https://arxiv.org/html/2308.01831v2

[^1_27]: https://jonathanbgn.com/2021/10/30/hubert-visually-explained.html

[^1_28]: https://openreview.net/pdf?id=kUuKFW7DIF

[^1_29]: https://transacl.org/index.php/tacl/article/view/3241

[^1_30]: https://opencodepapers-b7572d.gitlab.io/papers/text-free-prosody-aware-generative-spoken-language-modeling.html

[^1_31]: https://github.com/ga642381/SpeechPrompt

[^1_32]: https://www.semanticscholar.org/reader/f8292d4ddf7a6dfe240eeaa9685f5d18eed9a3f6?experiments=\&features=reader_skimming:true

[^1_33]: https://cljournal.org/index.php/cljournal/citationstylelanguage/get/acm-sig-proceedings?submissionId=216\&publicationId=180\&issueId=16

[^1_34]: https://cljournal.org/index.php/cljournal/citationstylelanguage/get/chicago-author-date?submissionId=216\&publicationId=180\&issueId=16

[^1_35]: https://cljournal.org/index.php/cljournal/citationstylelanguage/get/harvard-cite-them-right?submissionId=216\&publicationId=180\&issueId=16

[^1_36]: https://carlosholivan.github.io/audiolm-google-torch/

[^1_37]: https://www.ai4pharm.info/7fcf799f-e8c9-4041-8203-14468d4a0cc4

[^1_38]: https://cocoxu.github.io/CS8803-LLM-fall2024/slides/08a_Llama3.pdf

[^1_39]: https://martianlee.github.io/posts/2026-07-24-llama-3-paper-note

[^1_40]: https://self-supervised.cs.jhu.edu/fa2024/files/presentations/9-12-llama3-Zhao-Huang.pdf

[^1_41]: https://chael-chael.github.io/blog/llama3-tech-report/

[^1_42]: https://x.com/neilzegh/status/1567840002188378114

[^1_43]: https://hal.science/hal-05414211v1/file/llama2024llama3.pdf

[^1_44]: https://www.chapterpal.com/s/gw3vzkhz/audiolm-a-language-modeling-approach-to-audio-generation

[^1_45]: https://pixelbank.dev/concepts/llama-3-herd

[^1_46]: https://arxiv.org/html/2301.11325

[^1_47]: https://arxiv.org/html/2306.12925?\_immersive_translate_auto_translate

[^1_48]: interests.ai.native_audio_reasoning

[^1_49]: projects.inspirations.deep_teaching

[^1_50]: interests.audio_processing.wavelets

[^1_51]: interests.ai.multiscale_audio_representation

[^1_52]: https://www.perplexity.ai/search/4457a9a5-eb32-472a-b7e4-1b9642c2d105

[^1_53]: https://www.perplexity.ai/search/27553604-9ad2-4483-9afd-0271f8b7d2c2

[^1_54]: https://www.perplexity.ai/search/31ff3eda-6b69-4f5a-8eee-15fc31ce587a

[^1_55]: https://www.youtube.com/watch?v=3Q9A8izO-Ww

[^1_56]: https://www.youtube.com/watch?v=R-ayTtOQ9yw

[^1_57]: https://www.youtube.com/watch?v=QHGXQK7yzWk

[^1_58]: https://www.youtube.com/watch?v=otxLI-wB6hI

[^1_59]: https://www.youtube.com/watch?v=YqzARuSLQ0Y

[^1_60]: https://www.youtube.com/watch?v=v3MkGHCVMHw


---

# are the audio tokenizers BPE-like in terms of the statistical learning?

Usually, no—not in the specific sense of learning tokens by counting and merging frequent adjacent patterns. The common audio tokenizers we discussed learn tokens through clustering or neural vector quantization. But there is also an approach called **acoustic BPE** that applies actual BPE *after* audio has been discretized.[^2_1][^2_2]

The distinction is between learning which observations should share a symbol and learning which sequences of existing symbols should become larger symbols.

## BPE versus audio quantization

|  | Text BPE | Typical discrete audio tokenizer |
| :-- | :-- | :-- |
| Starting point | An existing discrete alphabet: bytes or characters | Continuous acoustic feature vectors |
| Statistical operation | Count adjacent symbol pairs and repeatedly merge frequent ones | Cluster vectors or learn an encoder and quantization codebook |
| What defines a token? | A particular sequence of underlying symbols | A region of a learned feature space |
| Temporal extent | Variable number of bytes or characters | Often a fixed frame interval, although variable-rate methods exist |
| Main training criterion | Frequent pair merges that shorten the sequence | Feature-space distortion, perceptual reconstruction, and/or representation-learning objectives |

BPE’s merge procedure is described in the tokenizer documentation; the clustering, quantization, and variable-rate audio alternatives are surveyed in the discrete speech-token review.[^2_3][^2_1]

### 1. BPE learns recurring sequences

Suppose an existing symbolic stream contains:

```text
a b a b a b c
```

If `a b` is the most frequent adjacent pair, BPE introduces a symbol `X = ab`:

```text
X X X c
```

It can then merge larger recurring patterns in subsequent iterations. Its core operation is a frequency-based decision over exact symbol identities—not a learned notion that two different inputs “sound similar.”[^2_3]

### 2. Audio clustering learns recurring types of observations

With HuBERT-plus-k-means tokenization, an encoder first produces vectors $h_t$. The clustering stage approximately minimizes

$$
\min_{\{c_k\}}
\sum_t \min_k \|h_t-c_k\|^2.
$$

Each frame is assigned the index of its nearest centroid:

$$
z_t=\arg\min_k\|h_t-c_k\|^2.
$$

Thus, different acoustic observations receive the same token because their representations are nearby—not because their IDs frequently occur next to each other. The centroids partition the representation space into Voronoi cells.[^2_1]

Frequency still matters statistically: regions containing many training observations contribute more terms to the clustering objective. But that is different from BPE’s explicit counting of adjacent pairs.

Also, the geometry being clustered is not necessarily raw acoustic geometry. HuBERT’s contextual representations were themselves learned through self-supervised prediction, so the encoder has already influenced which variations are considered similar.[^2_1]

### 3. Neural codecs learn symbols that support reconstruction

In a codec such as Mimi, the encoder, discrete codebooks, and waveform decoder form a learned compression system. The training signal rewards a representation that supports good reconstructed audio; Mimi also uses distillation to encourage linguistic information in a designated codebook. Its documented training includes adversarial and feature-matching objectives.[^2_4]

So the statistical question is closer to:

> “Which finite set of latent prototypes lets this encoder–decoder preserve the important properties of sound?”

rather than:

> “Which neighboring symbols occur often enough that we should give their concatenation its own ID?”

Residual vector quantization adds multiple successive approximations to a frame’s latent vector. Those successive codes are refinements of a representation, not BPE-style concatenations of neighboring time intervals.[^2_1]

## But you can put BPE on top of audio tokens

Once quantization has created a discrete alphabet, ordinary sequence-frequency methods become available:

```text
waveform
   ↓ learned encoder + quantizer
primitive audio IDs
   ↓ BPE
variable-length sequences represented by larger token IDs
```

“Acoustic BPE for Speech Generation with Discrete Tokens” does exactly this: it obtains discrete units from HuBERT and k-means, then merges frequent token patterns using BPE to reduce sequence length.[^2_2]

For example, an illustrative primitive sequence

```text
17 92 8 17 92 8 41
```

might become

```text
X X 41
```

where `X` expands to `17 92 8`.

BPE is lossless relative to that primitive token sequence: expanding the merged tokens recovers the original IDs. The preceding audio quantization can still be lossy relative to the waveform. Those are two separate compression operations.[^2_1]

Nor does a frequent merged pattern necessarily correspond to a word. Acoustic BPE discovers recurring sequences of the supplied units; linguistic alignment depends on what those underlying units encode and which patterns recur.[^2_2]

## The conceptual takeaway

There are really three distinct kinds of statistical learning:

1. Representation learning: which acoustic differences should the feature space preserve or suppress?
2. Quantization: which feature vectors should share a discrete symbol?
3. Sequence aggregation: which recurring strings of symbols deserve a larger symbol?

Common audio tokenizers primarily address the first two. BPE addresses the third—and can be added afterward. That separation is important because a more compact alphabet of acoustic patterns is not automatically a better alphabet for learning language. The encoder’s objectives and the structure preserved by its representations matter before any pair-merging begins.[^2_2][^2_1]

<span style="display:none">[^2_10][^2_11][^2_12][^2_13][^2_14][^2_15][^2_5][^2_6][^2_7][^2_8][^2_9]</span>

<div align="center">⁂</div>

[^2_1]: https://arxiv.org/html/2502.06490v2

[^2_2]: https://arxiv.org/html/2310.14580v4

[^2_3]: https://huggingface.co/docs/transformers/en/tokenizer_summary

[^2_4]: https://github.com/kyutai-labs/moshi

[^2_5]: https://huggingface.co/blog/edwixx/shrinking-full-duplex-speech-training-a-600m-moshi

[^2_6]: https://www.emergentmind.com/topics/audio-tokenization

[^2_7]: https://arxiv.org/html/2608.15799v1

[^2_8]: https://towardsdatascience.com/sesame-speech-model-how-this-viral-ai-model-generates-human-like-speech/

[^2_9]: https://aiengineeringfromscratch.com/lesson?path=phases/06-speech-and-audio/13-neural-audio-codecs

[^2_10]: https://erogol.substack.com/p/paper-review-moshi-a-speech-text

[^2_11]: https://aclanthology.org/2024.iwslt-1.16.pdf

[^2_12]: https://aclanthology.org/2026.icnlsp-1.30.pdf

[^2_13]: https://ravinkumar.com/GenAiGuidebook/audio/audio_tokenization.html

[^2_14]: https://www.linkedin.com/pulse/from-mel-spectrograms-neural-audio-codecs-how-modern-speech-ai-changed-cadfc

[^2_15]: https://arxiv.org/html/2410.00037v2


---

# something that's been on my mind is unsupervised methods for doing things like isolating different speakers and detecting different acoustic signals via advanced signal processing (splines, wavelets) in order to develop a teacher model that would help train the native audio speech model

Yes—this is a coherent direction, and it places the teacher at a useful point in the pipeline: learning how an acoustic scene is organized before asking a foundation model to learn language and conversation from it. The closest established connections are computational auditory scene analysis, unsupervised source separation, and teacher–student representation learning. Those fields provide concrete pieces of the approach, though not an established recipe for a speech-only conversational foundation model.[^3_1][^3_2][^3_3]

The version I would investigate is not simply “use wavelets to clean the audio.” It is:

> Build an offline inference system that proposes sources, tracks their relationships over time, and produces structured, uncertainty-aware training targets. Then train a neural student to infer and predict that structure from audio.

That is a proposed synthesis—not a claim that wavelets or splines already solve speaker separation or conversational learning.

## 1. Separate three problems that are easy to conflate

“Isolating speakers and detecting signals” contains several different inference tasks:


| Task | Desired result |
| :-- | :-- |
| Acoustic decomposition | Identify components such as harmonic trajectories, transients, modulation patterns, and noise-like energy |
| Source grouping and separation | Decide which components belong together and, optionally, reconstruct each source |
| Speaker tracking | Decide which speech segments belong to the same speaker across time, including after silence or overlap |

Classical auditory scene analysis explicitly distinguishes decomposing sound into elements from grouping those elements into auditory objects. Useful grouping cues include harmonicity, common onset and offset, temporal continuity, correlated modulation, and spatial information.[^3_4][^3_1]

That distinction matters for your teacher: finding a clean ridge in a time–frequency representation is not yet finding a speaker. A speaker is a persistent source whose acoustic realization changes substantially over time.

## 2. What wavelets and splines could each contribute

They have complementary roles rather than being competing tokenizers.

### Wavelets: expose structure across scales

A wavelet transform gives you a family of localized measurements:

$$
W_x(a,b)
=
\frac{1}{\sqrt{|a|}}
\int x(t)\,
\overline{\psi\!\left(\frac{t-b}{a}\right)}
\,dt.
$$

Scale $a$ and position $b$ let you examine different temporal and frequency resolutions. Wavelet-scattering constructions take this further: successive wavelet convolutions and modulus operations capture modulation structure, with averaging providing local translation invariance. Second-order coefficients can describe attacks and amplitude modulation that first-order summaries miss.[^3_5]

For a teacher, these are useful observations from which to propose:

- Harmonic families.
- Common amplitude-modulation patterns.
- Onset and offset coincidences.
- Persistent versus transient components.
- Cross-scale evidence that several components belong to one event.

The relevant precedent is auditory grouping, not “wavelet coefficient = speaker identity.” Harmonicity and coherent modulation are grouping evidence, not definitive source labels.[^3_1]

There is also an important choice about invariance: a representation designed to average away temporal shifts may be good for classification but inappropriate as the sole target for learning exact turn timing. Scattering’s averaging scale therefore belongs among the teacher’s design choices, not just its implementation details.[^3_5]

### Splines: express hypotheses about trajectories

A plausible role for splines is to parameterize inferred trajectories rather than treating every time–frequency measurement independently.

For example, a candidate frequency ridge could be represented as

$$
f_j(t)=\sum_m \beta_{jm} B_m(t),
$$

and fitted with a schematic objective

$$
\mathcal L_j
=
\mathcal L_{\mathrm{evidence}}(f_j;W_x)
+
\lambda_j
\int |f_j''(t)|^2\,dt.
$$

Here:

- The evidence term rewards following supported acoustic structure.
- The regularizer favors a smooth trajectory.
- Knots, breakpoints, or switching states allow discontinuities.

This is a proposed modeling choice. The established signal-processing connection is that instantaneous-frequency estimation uses time–frequency peaks, phase information, and smoothing; spline-based smoothing also appears in pitch-adaptive speech analysis.[^3_6][^3_7]

The teacher could similarly parameterize amplitude envelopes, spectral envelopes, or time-varying filter responses.

But smoothness alone cannot tell you which trajectory belongs to which speaker. It supplies a prior on component evolution; grouping and identity require additional evidence.

## 3. The teacher should infer a scene, not just emit a cleaner waveform

An illustrative output might be:

```text
For each candidate source:
    activity over time
    soft ownership of acoustic components
    harmonic / transient / noise-like structure
    trajectory estimates
    continuity links across gaps
    optional reconstructed waveform

For the scene:
    source-count hypotheses
    overlapping-activity structure
    unexplained residual
    confidence or competing explanations
```

These are proposed targets. Their attraction is that they expose intermediate structure without requiring transcripts or forcing the teacher to decide what was said.

I would especially distinguish:

- Source structure: which observations probably share a cause?
- Source reconstruction: what waveform could have produced them?
- Semantic interpretation: what does the source mean?

Auditory scene analysis provides precedent for the first two being related but distinct goals. It does not require starting with semantic recognition.[^3_4][^3_1]

### Why uncertainty belongs in the target

Consider a simple mono mixture:

$$
x(t)=s_1(t)+s_2(t).
$$

For any function $d(t)$,

$$
s'_1(t)=s_1(t)+d(t),
\qquad
s'_2(t)=s_2(t)-d(t)
$$

produces exactly the same mixture. Reconstruction consistency by itself therefore does not identify the true sources. You need assumptions or additional information to prefer one decomposition.

Wavelets change the representation of the evidence; they do not remove that ambiguity.

Consequently, I would prefer soft assignments or several plausible hypotheses over mandatory hard labels. A teacher’s smooth, visually convincing explanation should not automatically become ground truth for the student.

## 4. A particularly close precedent: MixIT and teacher–student MixIT

**MixIT** gives you a concrete way to learn separation without isolated reference sources.

Take two existing recordings, each potentially already a mixture:

$$
x^{(1)},\quad x^{(2)}.
$$

Construct a mixture of mixtures:

$$
y=x^{(1)}+x^{(2)}.
$$

A separator outputs several candidate sources:

$$
f_\theta(y)=
(\widehat s_1,\ldots,\widehat s_K).
$$

The training objective finds a grouping of those outputs whose sums reconstruct the two original recordings:

$$
\mathcal L_{\mathrm{MixIT}}
=
\min_{A}
\sum_{i=1}^{2}
D\!\left(
x^{(i)},
\sum_{k=1}^{K}A_{ik}\widehat s_k
\right).
$$

The original mixtures—not clean individual speakers—supply the supervision.[^3_2]

This is especially relevant to your idea because it supplies a training constraint rather than assuming the signal-processing teacher can always provide correct source labels.

There is also an unusually direct precedent in “Teacher-Student MixIT for Unsupervised and Semi-supervised Speech Separation”:

1. Train a teacher using MixIT.
2. Use its estimated sources as pseudo-targets.
3. Train a student with permutation-invariant training.

The paper reports that this procedure addresses the over-separation problem observed in the original MixIT approach. Its scope is speech separation, not conversational foundation-model learning, but the teacher-to-student mechanism is closely related to what you are proposing.[^3_8]

Your additional research question would be whether multiscale signal processing and structured trajectory inference make those teacher targets more reliable, informative, or sample-efficient.

## 5. How this would train a native-audio model

There are two different students you could train, and they should not be confused.

### A perceptual student

Input:

```text
raw mixture, possibly masked or corrupted
```

Targets:

```text
teacher's source structure, trajectories, masks, or latent representation
```

Its job is to amortize expensive inference: learn a fast mapping from observations to the teacher’s structured explanation.

A schematic loss is

$$
\mathcal L_{\mathrm{perception}}
=
\sum_j
\lambda_j w_j(x)
\,d_j\!\left(S_{\theta,j}(\widetilde x),T_j(x)\right),
$$

where $j$ indexes target types and $w_j$ expresses teacher confidence. This confidence weighting is a design proposal; it would need calibration, not merely a heuristic score.

For unordered sources, the matching must account for permutations: “source 1” has no inherent identity across independently processed examples. Teacher–student MixIT uses permutation-invariant training for the corresponding source-target problem.[^3_8]

### A predictive conversational student

Input:

```text
past audio and past inferred scene structure
```

Targets:

```text
future audio representations and/or future scene structure
```

This student must learn temporal prediction, not just recognize what is already present.

For example:

$$
p_\theta\!\left(
Z_{t:t+H}
\mid
x_{\le t}
\right),
$$

where $Z$ could include speaker activity, source-conditioned representations, and acoustic codes.

The conceptual bridge is that the teacher can make the objects being predicted more structured. It does not eliminate the need to learn the distribution of what happens next.

Masked teacher–student latent prediction already has a strong precedent in data2vec: the student predicts contextualized teacher representations from a masked input. However, that establishes a representation-learning method, not by itself a causal conversational generator.[^3_3]

### Keep the teacher’s information advantage explicit

An offline teacher might inspect an entire conversation before linking two segments to the same source. That can produce useful training targets.

But a real-time student cannot always recover the same answer from past audio alone. The training task should distinguish:

- Denoising or recognition from an incomplete view.
- Retrospective inference using future context.
- Forecasting an uncertain future.

Otherwise, the loss can penalize the student for information it could not possibly possess.

## 6. What I would test before committing to a foundation-model architecture

I would formulate the initial hypothesis narrowly:

> A multiscale, structured acoustic teacher provides better training targets for source-aware predictive representations than a comparable unstructured teacher.

That leaves the eventual Transformer and tokenizer open.

### First experiment: isolate the contribution of the teacher

Compare:


| Variant | Purpose |
| :-- | :-- |
| Learned audio encoder without your teacher | Establish the representation-learning baseline |
| Wavelet/scattering targets | Test the value of fixed multiscale structure |
| Multiscale targets plus trajectory fitting | Test the contribution of structured temporal inference |
| Same system plus source grouping | Test whether grouping adds useful information |
| Same system plus confidence filtering or weighting | Test whether handling ambiguity improves learning |

Keep the student architecture and training budget comparable. Otherwise, an improvement cannot be attributed specifically to the teacher.

### Use evaluation sources you did not use as teacher labels

For initial controlled tests, combine held-out isolated recordings so the source waveforms are known during evaluation. Training can still remain unlabeled.

Evaluate separately:

- Separation quality.
- Speaker/source continuity, including identity switches.
- Activity and overlap timing.
- Preservation of short events and non-speech vocalizations.
- Confidence calibration.
- Student predictive performance at several time horizons.

Then test on real overlapping conversations. The distinction matters because MixIT’s published work explicitly investigates learning and adaptation on real-world mixtures, while synthetic mixtures alone do not establish performance in that setting.[^3_9][^3_2]

Finally, assess conversational or linguistic benefit separately. Better separation is an intermediate result; it is not proof of better semantic learning.

## 7. The main failure modes to watch

I would treat these as central experimental questions:

- Over-separation: splitting one speaker into several “sources,” a documented issue for MixIT.[^3_8]
- Under-separation: grouping two speakers because they share acoustic characteristics.
- Identity drift: maintaining a smooth trajectory while silently switching which source it follows.
- Excessive smoothing: removing short events the conversational model needs to preserve.
- Misplaced invariance: discarding pitch or timing variation that carries useful interactional information.
- Teacher imitation: learning the teacher’s preferred decomposition rather than a robust property of the scene.
- Front-end gains without downstream gains: improving reconstruction or tracking without helping language prediction.

The middle items are hypotheses to test, not reasons to reject the approach.

## Bottom line

The strongest version of your idea is a **structured acoustic teacher**, not merely a sophisticated denoiser:

$$
\text{unlabeled audio}
\;\longrightarrow\;
\text{multiscale evidence}
\;\longrightarrow\;
\text{candidate sources and temporal relationships}
\;\longrightarrow\;
\text{student representation and prediction}.
$$

Wavelets can supply multiscale observations; splines can parameterize coherent trajectories; grouping constraints can connect components into sources; mixture-based self-supervision can constrain the decomposition. The literature supports those ingredients individually and provides direct precedents for unsupervised separation teachers. What remains an open, testable research hypothesis is whether combining them yields a better substrate for learning native-audio conversation.[^3_2][^3_1][^3_5][^3_8]

<span style="display:none">[^3_10][^3_11][^3_12][^3_13][^3_14][^3_15][^3_16][^3_17][^3_18][^3_19][^3_20][^3_21][^3_22][^3_23][^3_24][^3_25][^3_26][^3_27][^3_28][^3_29][^3_30][^3_31][^3_32]</span>

<div align="center">⁂</div>

[^3_1]: https://pmc.ncbi.nlm.nih.gov/articles/PMC5108797/

[^3_2]: https://proceedings.neurips.cc/paper/2020/hash/28538c394c36e4d5ea8ff5ad60562a93-Abstract.html

[^3_3]: https://arxiv.org/html/2202.03555

[^3_4]: https://www.ee.columbia.edu/~dpwe/talks/oldenburg-casa-2005-06.pdf

[^3_5]: https://arxiv.org/abs/1304.6763

[^3_6]: https://www.math.ucdavis.edu/~saito/data/sonar/boashash2.pdf

[^3_7]: https://www.academia.edu/17925513/Restructuring_speech_representations_using_a_pitch_adaptive_time_frequency_smoothing_and_an_instantaneous_frequency_based_F0_extraction_Possible_role_of_a_repetitive_structure_in_sounds

[^3_8]: https://arxiv.org/abs/2106.07843

[^3_9]: https://ami-mixit.github.io/

[^3_10]: https://google-research.github.io/sound-separation/papers/mcmixit/

[^3_11]: https://www.semanticscholar.org/paper/Deep-Scattering-Spectrum-Andén-Mallat/209826c2ce8352390ccd9f19864186a60739f3f3

[^3_12]: https://braininformatics.springeropen.com/articles/10.1007/s40708-015-0016-0

[^3_13]: https://excel.fit.vutbr.cz/submissions/2021/035/35.pdf

[^3_14]: https://alberto.bietti.me/files/scattering.pdf

[^3_15]: http://www.dcs.shef.ac.uk/~guy/pdf/csl.pdf

[^3_16]: https://par.nsf.gov/servlets/purl/10313551

[^3_17]: https://www.media.mit.edu/projects/computational-auditory-scene-analysis/overview/

[^3_18]: https://sonicfield.org/wiki/computational-auditory-scene-analysis

[^3_19]: https://en.wikipedia.org/wiki/Computational_auditory_scene_analysis

[^3_20]: https://laslab.org/wp-content/uploads/2021/09/the_auditory_organisation_of_speech_and_other_sources_in_listeners_and_computational_models.pdf

[^3_21]: https://arxiv.org/html/2502.12031v1

[^3_22]: https://www.sciencedirect.com/science/article/pii/S0165168426002380

[^3_23]: https://www.emergentmind.com/topics/mixit-model

[^3_24]: https://ai.meta.com/blog/the-first-high-performance-self-supervised-algorithm-that-works-for-speech-vision-and-text/

[^3_25]: https://lacuna.tiptreesystems.com/work/teacher-student-mixit-for-unsupervised-and-semi-supervised

[^3_26]: https://blog.paperspace.com/data2vec/

[^3_27]: https://github.com/arxyzan/data2vec-pytorch

[^3_28]: https://proceedings.neurips.cc/paper/2020/file/28538c394c36e4d5ea8ff5ad60562a93-Paper.pdf

[^3_29]: https://github.com/HaotianBao/Ridge-Extraction

[^3_30]: https://dl.acm.org/doi/10.1016/j.dsp.2014.09.008

[^3_31]: projects.audio.cwt_speech_model

[^3_32]: https://www.perplexity.ai/search/c3341183-6a6f-49b2-ab5e-c925ea89d299


---

# well, i feel like the advanced signal processing could do a few things. it could be useful for training the teacher and providing a non-causal teacher with privileged information about the signal. but also more conventional applications of signal processing audio such denoising and normalizing the signal, extracting features for clustering. also would it make sense to decompose the audio signal into time-frequency domain (think spectrograms or a wavelet version of same; a wavelet transform could offer increased temporal resolution at higher frequencies, where it matters more, and I feel like tokenization could be very rich if it was done on (t,f) ). what i'm going for is the audio parallel to "deep teaching" from autonomous driving. "deep generative priors" will be important. very likely some information geometry to be considered.

Yes. You are describing a broader role for signal processing than I gave it: not just a separation front end, but an analysis and inference framework that can help construct the teacher, supply privileged training information, organize representations, and define what gets tokenized.

Those roles are compatible. And tokenizing a multiresolution time–frequency representation is technically sensible: spectrogram-patch models already establish that Transformers can learn directly from localized $(t,f)$ regions. Your more distinctive proposal is to combine that representation with structured inference and generative priors, rather than simply treating the spectrogram as an image.[^4_1]

The useful connection to **Deep Teaching** is the ambition to obtain training structure algorithmically from raw observations without human annotations. Helm.ai publicly describes that ambition, but its method remains proprietary; its public descriptions are not sufficient to reproduce an audio equivalent. We should distinguish that inspiration from the specific mechanisms we design.[^4_2][^4_3]

## 1. Signal processing can occupy several different places

I would separate your proposal into four complementary roles:


| Role | Possible contribution |
| :-- | :-- |
| Conditioning the observations | Estimate noise, handle gain variation, detect clipping, produce alternative normalized views |
| Constructing representations | Multiresolution spectra, complex wavelet coefficients, envelopes, modulation features, trajectory descriptors |
| Supporting teacher inference | Whole-recording analysis, source grouping, cross-scale consistency, generative reconstruction, uncertainty estimation |
| Defining student targets and tokens | Local patches, inferred acoustic objects, continuous features, quantized latents, posterior distributions |

This is a proposed decomposition of your architecture, not a requirement that all four use the same representation.

In particular, the teacher’s analysis representation, the student’s input, and the conversational model’s generative tokens need not be identical. A teacher can use expensive redundant measurements to infer a compact target. That distinction lets you exploit rich signal processing without requiring the conversational model to autoregress over every coefficient.

## 2. Time–frequency tokenization makes sense—but “token” has several meanings

There are at least three materially different possibilities.

### A. Continuous patch tokens

Take a region of a spectrogram or scalogram, encode it, and attach its coordinates:

$$
e_i
=
E_\phi\!\left(W_x|_{R_i}\right)
+
P(t_i,f_i,\Delta t_i,\Delta f_i).
$$

Here $R_i$ is a time–frequency region and $e_i$ is a continuous vector.

This is already a Transformer token, even though it is not an integer vocabulary ID. Audio-MAE provides a direct precedent: it encodes spectrogram patches and learns through masked reconstruction. Its reported results concern representation learning and classification, not a full conversational generator.[^4_1]

### B. Discrete patch tokens

Quantize that patch embedding:

$$
z_i=Q\!\left(E_\phi(W_x|_{R_i})\right).
$$

Now a token indexes a learned type of local spectrotemporal pattern.

This is the natural extension of the quantization discussion: the object being clustered is no longer necessarily a full-band temporal frame. It can be a localized time–frequency feature.

### C. Structured or object-level tokens

Rather than using a fixed rectangular patch, let the teacher propose an object:

```text
harmonic family
onset-linked component group
transient
noise-like interval
frequency trajectory
source-conditioned acoustic event
```

Then encode its support, parameters, relationships, and uncertainty.

This last option is a research proposal, but it follows a meaningful distinction: a harmonic family can occupy separated frequency bands while belonging to one source. Local patches and inferred acoustic objects are not the same units.

You could also combine them: local tokens preserve evidence, while object-level tokens summarize the teacher’s interpretation.

## 3. Your wavelet intuition is right, with one qualification

For a fixed-shape wavelet, scaling changes both the effective duration and bandwidth. In a constant-Q-like construction, the rough relationships are

$$
\Delta t(f)\propto \frac{1}{f},
\qquad
\Delta f(f)\propto f.
$$

Higher-frequency filters therefore have shorter temporal support and broader absolute bandwidth; lower-frequency filters have longer temporal support and narrower bandwidth. Constant-Q representations explicitly maintain an approximately constant ratio of center frequency to bandwidth.[^4_4]

So yes: this supplies a principled nonuniform tiling rather than imposing the same analysis window everywhere.

The qualification is to “where it matters more.” High-frequency temporal detail can matter, but frequency alone does not determine the temporal precision needed by the task. The transform supplies a resolution tradeoff—not an automatic importance allocation.

Also distinguish:

- Analysis resolution: how much a filter smears an event.
- Sampling density: how often you evaluate its output.
- Token allocation: how many model tokens you devote to it.

Evaluating a long-window transform at very short hops produces densely sampled measurements, not equivalently precise temporal localization. Window duration and frame step play different roles.[^4_4]

That gives you an interesting design freedom: use the transform to obtain multiscale evidence, then allocate tokens according to evidence complexity or uncertainty rather than copying the transform grid literally.

### Richness versus redundancy

A dense scalogram can be useful to a teacher precisely because it contains overlapping measurements. But that redundancy need not become student sequence length.

A plausible arrangement is:

```text
dense multiresolution analysis
             ↓
teacher integrates redundant evidence
             ↓
compact, uncertainty-aware representations
             ↓
student tokens
```

This is where splines and other structured approximators could help: describe a coherent trajectory with parameters rather than spending tokens on every sampled point.

## 4. Phase and reconstruction need an explicit decision

“Spectrogram” often means magnitude or power. That is different from retaining the complex STFT or complex wavelet coefficients.

For your proposed system, I would make the choice explicit:

- A magnitude-based view may be useful for grouping or clustering.
- Complex coefficients or waveform access can support phase-sensitive reconstruction.
- A generative decoder may reconstruct audio from a compressed latent rather than invert the teacher’s display representation.

You do not have to choose one representation for every purpose.

A useful precedent is DDSP: it predicts parameters for oscillators, filters, and reverberation, then compares generated and observed audio through multiscale spectral losses. The representation used to measure reconstruction error is not the same thing as the representation used to synthesize the waveform.[^4_5][^4_6]

That separation fits your idea particularly well.

## 5. Generative priors supply an explanatory model, not just features

This is the most substantive step beyond “extract good features and cluster them.”

An illustrative acoustic observation model is

$$
x_m(t)
=
\sum_{k=1}^{K}
\bigl(h_{mk}*G_\theta(z_k)\bigr)(t)
+
\epsilon_m(t),
$$

where:

- $G_\theta(z_k)$ generates a candidate source.
- $h_{mk}$ models the path from source $k$ to microphone $m$.
- $\epsilon_m$ accounts for noise and model mismatch.

A teacher could infer source latents and scene parameters through an objective such as

$$
\widehat z,\widehat h
=
\arg\min_{z,h}
\sum_r
\alpha_r
D_r\!\left(
A_r x,\,
A_r\mathcal M_h(G_\theta(z))
\right)
+
\lambda R(z,h),
$$

where $A_r$ denotes different analysis operators or resolutions.

This is a proposed formulation, not a disclosed Helm.ai algorithm. Its point is that the teacher searches for explanations that can generate observations consistent with the recording.

### Why a deep prior changes the inverse problem

A learned generator restricts candidate explanations to its range. Instead of fitting an arbitrary waveform, inference searches over a lower-dimensional latent description.

Hand and Voroninski analyze this idea mathematically for inverse problems involving deep generative networks. Under particular assumptions about network weights, layer sizes, and observations, they establish favorable properties of the nonconvex recovery landscape. Those guarantees do not automatically apply to trained speech generators, source mixtures, or magnitude spectrogram measurements.[^4_7]

That is the precise connection worth investigating—not a generic assertion that “audio lies on a manifold, so inversion should work.”

### The prior itself must be learned

There is a bootstrap problem:

> Where does a good generative prior come from before the teacher can perform reliable inference?

A practical research program could alternate between learning a generator from unlabeled audio and using it for improved inference. Alternatively, it could begin with a hybrid generator containing known signal-processing components and learned residual structure.

DDSP establishes that classical synthesis components can be integrated with neural learning and can reduce the amount the network must learn from scratch. It does not establish that its particular synthesis model is sufficient for arbitrary conversational audio.[^4_6][^4_5]

The model-mismatch term matters here: a prior that cannot represent whispers, unusual voices, transients, or background events may explain them incorrectly rather than merely assign high uncertainty.

## 6. A noncausal teacher can have several kinds of privilege

Your use of “privileged information” is important. I would distinguish:

1. Temporal privilege: access to future audio.
2. Computational privilege: expensive optimization, multiple candidate explanations, and iterative refinement.
3. Measurement privilege: additional microphones or recording channels, if available.
4. Analytical privilege: multiple transforms and whole-recording statistics that the deployed student does not compute.

Multiple deterministic transforms of the same recording do not add information in the strict statistical sense. They can nevertheless make different structure accessible to a limited inference algorithm. Future samples and extra microphones can supply genuinely additional observations relative to the student’s input.

The teacher might estimate

$$
q_T(z_t\mid x_{1:T}),
$$

while a streaming student learns

$$
q_S(z_t\mid x_{\le t}).
$$

Distillation does not imply that the student can recover every retrospective teacher decision perfectly. It can learn the distribution of plausible explanations given the evidence it actually has. A fixed-lag student,

$$
q_S(z_t\mid x_{\le t+\delta}),
$$

is another design point if a small delay is acceptable.

This is one reason posterior or soft targets are attractive: they can represent uncertainty instead of converting the teacher’s retrospectively chosen interpretation into an allegedly obvious real-time label.

## 7. Information geometry has a concrete role here

There are several distinct geometries—not one generic “audio manifold.”

### Statistical distinguishability

Suppose your generative observation model defines $p(x\mid z)$. Its Fisher information is

$$
F(z)
=
\mathbb E_{x\sim p(x\mid z)}
\left[
\nabla_z\log p(x\mid z)
\nabla_z\log p(x\mid z)^\top
\right].
$$

This measures how changes in the latent parameters change the observation distribution. Fisher information is directly connected to inverse-problem sensitivity and identifiability.[^4_8]

For a Gaussian observation model with fixed covariance,

$$
x\mid z\sim
\mathcal N(\mu(z),\Sigma),
$$

the corresponding metric is

$$
F(z)=J_\mu(z)^\top\Sigma^{-1}J_\mu(z).
$$

This is a pullback geometry: distances in latent space reflect distinguishable changes in the generated observations, rather than arbitrary coordinate differences. Pulling decoder-distribution geometry back into latent space is an established construction.[^4_9][^4_10]

For your teacher, that suggests research uses such as:

- Identifying latent directions the recording constrains poorly.
- Comparing candidate explanations in an observation-sensitive metric.
- Designing confidence measures.
- Allocating representational precision where changes are detectable.

These are applications to investigate, not guaranteed improvements.

### Optimization geometry

A well-conditioned local metric and a globally tractable optimization landscape are different properties.

The Hand–Voroninski results concern the recovery objective’s landscape under specified generative-network assumptions. Fisher geometry concerns statistical distinguishability. Neither substitutes for the other.[^4_7][^4_8]

### Representation geometry

The metric used for clustering is a third choice. Euclidean distance between spectrogram patches, a distance between posterior distributions, and a decoder-induced distance between latents can group observations differently.

So information geometry becomes useful once you specify:

> Which distributions or generative explanations should be considered close, and why?

There is no need to select a particular curvature or manifold family before answering that.

## 8. How I would formulate your overall hypothesis

I would not reduce it to “better preprocessing improves a codec.” A more faithful formulation is:

> A multiresolution acoustic inference system, constrained by generative priors and trained without linguistic annotation, can produce representations and probabilistic targets that make native-audio predictive learning more efficient.

That leaves open whether the eventual tokens are patches, objects, source-conditioned latents, or a combination.

The corresponding architecture could be:

```text
                            OFFLINE
Raw recordings
      │
      ├── raw / conditioned views
      ├── multiresolution complex analysis
      └── whole-recording evidence
                    │
       generative inference + consistency
                    │
       posterior targets / structured latents
                    │
                    ▼
                         STUDENT
Past audio ──► causal representation ──► predictive model
                                           │
                                  generative audio decoder
```

The teacher can be analytically elaborate while the deployed model remains comparatively simple.

## Conclusion

Your proposal makes sense as an integrated learning framework, not just as an audio-cleaning pipeline. Time–frequency tokenization is viable; multiresolution analysis gives a principled way to vary resolution; structured generative models can turn analysis into inverse inference; and information geometry can make uncertainty and similarity more precise. Existing work supports those ingredients, but not yet the whole proposed route to conversational learning.[^4_10][^4_5][^4_1][^4_4][^4_7]

The central design question is therefore not “wavelets or neural codecs?” It is: what latent explanation of the signal should the teacher infer, what evidence and prior make that explanation credible, and which parts should the student learn to recognize or predict?

<span style="display:none">[^4_11][^4_12][^4_13][^4_14][^4_15][^4_16][^4_17][^4_18][^4_19][^4_20][^4_21][^4_22][^4_23][^4_24][^4_25][^4_26][^4_27][^4_28][^4_29][^4_30][^4_31][^4_32][^4_33]</span>

<div align="center">⁂</div>

[^4_1]: https://arxiv.org/abs/2207.06405

[^4_2]: https://helm.ai/post/deep-teaching

[^4_3]: https://helm.ai/technology

[^4_4]: https://arxiv.org/html/2603.14917v1

[^4_5]: https://iclr.cc/virtual_2020/poster_B1x1ma4tDr.html

[^4_6]: https://magenta.withgoogle.com/ddsp

[^4_7]: https://proceedings.mlr.press/v75/hand18a.html

[^4_8]: https://arxiv.org/abs/1203.5397

[^4_9]: https://www.cs.toronto.edu/~rgrosse/courses/csc2541_2022/readings/L03_metrics.pdf

[^4_10]: https://orbit.dtu.dk/files/277789238/infgeom.pdf

[^4_11]: http://proceedings.mlr.press/v75/hand18a/hand18a.pdf

[^4_12]: https://www.semanticscholar.org/paper/Global-Guarantees-for-Enforcing-Deep-Generative-by-Hand-Voroninski/7f040fe8c563e7e3fb358f234e05282b57a9ca6e

[^4_13]: https://helm.ai/post/a-deeper-dive-into-deep-teaching

[^4_14]: https://nuit-blanche.blogspot.com/2017/05/global-guarantees-for-enforcing-deep.html

[^4_15]: https://par.nsf.gov/biblio/10157455

[^4_16]: https://dustingmixon.wordpress.com/2017/05/31/global-guarantees-for-enforcing-deep-generative-priors-by-empirical-risk/

[^4_17]: https://www.forbes.com/sites/sabbirrangwala/2024/10/31/unsupervised-learning-enables-scalability-for-autonomous-vehicles/

[^4_18]: https://www.automotiveworld.com/news/helm-ai-extends-foundation-models-beyond-automotive/

[^4_19]: https://www.emergentmind.com/topics/audiomae-42b25767-36f9-473b-a3ed-885b93fbd51f

[^4_20]: https://www.chapterpal.com/topic/audio-classification

[^4_21]: https://www.globenewswire.com/news-release/2020/06/15/2048007/0/en/helm-ai-pioneers-breakthrough-deep-teaching-of-neural-networks.html

[^4_22]: https://github.com/rishikksh20/AudioMAE-pytorch

[^4_23]: https://arxiv.org/html/2609.31107v1

[^4_24]: https://www.semanticscholar.org/paper/DDSP:-Differentiable-Digital-Signal-Processing-Engel-Hantrakul/468aa95cfdf66da9fc3dc6a1b9042a52a6ec99c6

[^4_25]: https://www.jhuapl.edu/spsa/pdf-spsa/jcgs_infomatrix.pdf

[^4_26]: https://wittman.physics.ucdavis.edu/Fisher-matrix-guide.pdf

[^4_27]: https://pmc.ncbi.nlm.nih.gov/articles/PMC13585257/

[^4_28]: https://openreview.net/forum?id=wRx3STgZ6ybW

[^4_29]: https://arxiv.org/audio/2207.06405

[^4_30]: https://arxiv.org/html/2608.13724v1

[^4_31]: https://www.perplexity.ai/search/de70a5ca-fcc6-4d72-9386-adf6f58e0211

[^4_32]: https://www.perplexity.ai/search/74e641c5-4f4e-4814-aa06-3346c60feb8b

[^4_33]: https://www.perplexity.ai/search/4beec138-91bd-4898-ad12-6bdd59b61e7f


---

# im not sure if distillation is what i meant by teaching. i meant teaching in deep teaching sense, which i don't think involves distillation. i know that helm's original deep teaching method involved some combination of themes from voroninski's academic works such as phase retrieval / compressive sensing, optimization, deep learning / generative priors and a transformer model. if you look at the helm patents, they dont give away the secrets but they do strongly suggest continuity in this regard. and what exactly teaching means in this sense is what i'm trying to figure out for audio models

You’re right. I prematurely translated “teaching” into a teacher–student distillation architecture. That narrowed your idea in a way you did not intend.

The more faithful question is: how can mathematical structure, observation models, and learned priors make raw audio sufficiently informative to train a perceptual and conversational model without human labels? That does not require a separate network whose outputs another network imitates.

That reading is supported by Helm’s own descriptions. Helm explicitly likens Deep Teaching to reconstruction in compressive sensing using “structural and relational assumptions.” Voroninski also describes replacing annotation with mathematical models that are sufficiently informative about the task. Neither statement defines Deep Teaching as distillation.[^5_1][^5_2]

## What the public evidence actually establishes

There are three evidence layers worth keeping distinct.

### 1. Helm’s explanation: design the learning problem

Helm’s 2020 account emphasizes:

- Reconstruction-like reasoning.
- Structural and relational assumptions.
- Temporal and spatial contiguity.
- Object permanence.
- Extracting enough learning signal per observation.[^5_1]

In a later interview, Voroninski describes the work more directly:

> “manufacturing the appropriate kinds of mathematical models that are both sufficiently informative about the task”

He connects this to his compressive-sensing background and exploiting data structure to solve inverse problems with fewer observations.[^5_2]

This suggests that the crucial intellectual work is constructing an informative mathematical learning problem—not necessarily constructing a more knowledgeable neural “teacher.”

That is an interpretation of the public explanation, not a reconstruction of the proprietary algorithm.

### 2. The academic lineage: recovery under structured priors

Voroninski’s work includes phase retrieval, compressed sensing, and recovery with deep generative priors. Those concern questions such as:

$$
y=\mathcal A(x),\qquad x=G(z),
$$

and therefore

$$
\widehat z
=
\arg\min_z
D\!\left(\mathcal A(G(z)),y\right).
$$

The unknown is constrained to a structured class—in this case the range of a generator—rather than being an arbitrary high-dimensional signal. His work with Hand analyzes when such nonconvex recovery objectives have favorable landscape properties under specified assumptions.[^5_3][^5_4]

But there is a critical distinction:

> A theorem about recovering a signal with a given generative prior is not yet an algorithm for learning that prior, learning perceptual categories, or learning conversation.

Those are additional problems. The academic work supports a mathematical direction; it does not expose Helm’s complete training method.[^5_4]

### 3. The patents: concrete examples of problem formulation

I checked two Helm patents. They show substantive mechanisms, but neither should be treated as the definitive disclosure of original Deep Teaching.


| Patent | What it actually discloses |
| :-- | :-- |
| US12579725B1, “Camera-invariant 3D property formulation” | Reformulate predicted quantities so that camera-dependent ambiguity is handled explicitly; train on camera-invariant targets and recover absolute quantities using camera parameters |
| US12205197B1, “Label image synthesis using generative AI” | Generate images conditioned on spatial label prompts, creating image–label training pairs |

[^5_5][^5_6]

The first is particularly relevant to your question. It argues that directly predicting absolute distance from an image without camera information is ill-posed, then changes the target representation. It also describes training labels obtained from sources including LiDAR and geometric computations, alternative architectures including Transformers, and optional reuse of smoothed model predictions as training data. Thus it contains several mechanisms—not one universal “teaching” operation.[^5_5]

The second demonstrates generative construction of training examples, not necessarily distillation. It is also a later generative-synthesis disclosure, so it should not be projected backward as the original annotation-free recipe.[^5_6]

These documents support continuity in mathematical problem structuring, generative modeling, and training-data construction. They do not establish the exact phase-retrieval/compressive-sensing/Transformer combination used in the original system, nor whether distillation was absent from every part of it.

## What “teaching” could mean for your audio problem

I would now frame your idea around a **teaching mechanism**, not presume a teacher network.

An operational definition for your research could be:

> A teaching mechanism turns unlabeled observations, structural assumptions, and learned priors into constraints that make useful latent structure learnable.

That is our proposed terminology, not an official definition of Helm’s method.

There are several ways such a mechanism could operate without distillation.

### 1. Observational consistency supplies the learning signal

Suppose a model infers acoustic causes $z$, with nuisance parameters $\eta$ for channel, room, or recording effects:

$$
\widehat x=\mathcal R_\theta(z,\eta).
$$

Instead of matching another model’s answers, train the inferred explanation to account for the observations:

$$
\mathcal L
=
\sum_r
D_r\!\left(
A_r x,\,
A_r\mathcal R_\theta(z,\eta)
\right)
+
\lambda\,\Omega(z,\eta).
$$

Here:

- $A_r$ are analysis operators at different resolutions.
- $\mathcal R_\theta$ is a generative observation model.
- $\Omega$ encodes structural assumptions.

The supervision comes from whether the proposed causes explain the recording under the model.

This is an illustrative audio formulation. DDSP provides a relevant concrete precedent for combining differentiable signal-processing components with neural learning and multiscale spectral reconstruction objectives, though not for the whole conversational-learning problem.[^5_7][^5_8]

Importantly, the number of transform coefficients is not the amount of independent information. Multiple views of the same waveform can improve conditioning or expose structure without creating new observations.

### 2. Relations between observations supply the learning signal

Your system could constrain how its explanation changes when the observation changes.

For example, introduce a known time shift $\Delta$. A candidate source-activity representation should shift correspondingly:

$$
F(T_\Delta x)\approx T_\Delta F(x).
$$

For a controlled gain change, perhaps source identity should remain stable while an amplitude variable changes. For a known mixing operation, the inferred scene should obey an appropriate composition relation.

The key is that the expected relation is specified by the transformation and the representation—not produced by a pretrained teacher.

However, these relations must be selective. If you impose invariance to a transformation that changes a useful conversational cue, you teach the model to discard that cue. “Normalize everything” is not a neutral operation.

### 3. Inverse inference and prior learning can be coupled

Instead of a fixed teacher producing labels, you could alternate:

1. Infer latent explanations using the current generative model and structural constraints.
2. Update the generative model using those explanations.
3. Revisit the explanations as the model improves.

A proposed probabilistic formulation is

$$
p_\theta(x,z,\eta)
=
p_\theta(x\mid z,\eta)\,
p_\theta(z)\,
p(\eta).
$$

One could optimize likelihood or a variational objective such as

$$
\mathcal L_{\mathrm{ELBO}}
=
\mathbb E_{q_\phi(z,\eta\mid x)}
[\log p_\theta(x\mid z,\eta)]
-
\mathrm{KL}\!\left(
q_\phi(z,\eta\mid x)
\parallel p_\theta(z)p(\eta)
\right).
$$

Here the inference model and generator learn together. There need be no separately pretrained teacher and no imitation loss.

This equation is a candidate design vocabulary, not evidence that Helm uses variational inference.

The substantive problem is specifying a model whose latent variables capture useful causes rather than arbitrary encodings. Reconstruction alone does not settle that.

## Where your signal processing enters this interpretation

Your wavelets, splines, normalization, clustering, and generative priors need not all become labels. They can participate in different mathematical roles:


| Ingredient | Possible role in the teaching mechanism |
| :-- | :-- |
| Multiresolution transforms | Define observations and discrepancies at useful scales |
| Splines or structured bases | Parameterize coherent trajectories and reduce the search space |
| Noise and channel estimation | Separate uncertainty and recording effects from source structure |
| Clustering | Propose latent categories or initialize a structured model |
| Generative priors | Restrict candidate explanations to plausible signals |
| Noncausal processing | Infer whole-recording relationships and latent trajectories |
| Information geometry | Characterize distinguishability, uncertainty, and conditioning |

This table describes possible research roles, not a claim that their combination automatically yields an identifiable model.

The connection to the camera-invariant patent is especially useful: mathematical insight can improve learning by changing *what the network is asked to infer*, rather than merely changing its architecture or supplying more targets.[^5_5]

For audio, the analogous question could be:

> Which quantities are actually recoverable from this recording, and which become ambiguous because source properties, room acoustics, microphone response, and gain have been entangled?

That is a more foundational question than deciding whether the token grid should be rectangular.

## What information geometry would help you decide

If your model defines an observation distribution $p(x\mid z,\eta)$, information geometry gives a precise way to ask whether different latent explanations are distinguishable. Fisher information is directly relevant to inverse-problem sensitivity and identifiability.[^5_9]

This matters because a learning objective may otherwise demand recovery of a parameter that the recording cannot determine.

There are also unavoidable equivalences. Permuting source indices does not change a mixture. Depending on the forward model, scaling a source and inversely scaling its channel can also preserve the observation. You may need to learn an equivalence class of explanations, fix a convention, or introduce additional evidence—not penalize the model for choosing an equivalent parameterization.

That is separate from asking whether optimization finds a good solution. Statistical identifiability and favorable optimization geometry are different requirements. The generative-prior recovery literature addresses the latter under specific assumptions; it does not make arbitrary audio decompositions uniquely recoverable.[^5_4][^5_9]

## The central question is not yet “who teaches whom?”

It is:

> What objective and structural assumptions make an otherwise unlabeled recording informative about the latent distinctions you want the model to learn?

For a useful answer, you would need to specify:

1. The latent distinctions: source identity, activity, acoustic events, content-bearing structure, recording effects.
2. The observation model: how those variables jointly produce the available audio.
3. The constraints: what remains stable, what changes predictably, and what must reconstruct consistently.
4. The ambiguities: which distinctions cannot be resolved from the observations.
5. The learning procedure: joint optimization, alternating inference and learning, constrained prediction, or some combination.

Only after that does it make sense to decide whether a separate teacher model, pseudo-label pipeline, or distillation stage would help. Those are implementation choices, not what “teaching” must mean.

So the correction to my previous answers is substantive: you are investigating how to construct the source of supervision itself, through an audio-specific mathematical model of the observations. I should not have assumed you were asking how to transfer an already-constructed representation from a teacher network into a student. Helm’s public descriptions support the former interpretation much more directly than they support my earlier distillation framing.[^5_2][^5_1]

<span style="display:none">[^5_10][^5_11][^5_12][^5_13][^5_14][^5_15][^5_16][^5_17][^5_18][^5_19][^5_20][^5_21][^5_22][^5_23][^5_24][^5_25][^5_26][^5_27][^5_28][^5_29][^5_30][^5_31][^5_32][^5_33][^5_34][^5_35][^5_36][^5_37][^5_38][^5_39][^5_40][^5_41][^5_42][^5_43][^5_44][^5_45][^5_46][^5_47]</span>

<div align="center">⁂</div>

[^5_1]: https://helm.ai/post/can-we-train-self-driving-ai-to-be-100000x-cheaper

[^5_2]: https://burklandassociates.com/podcasts/a-fascinating-look-at-a-groundbreaking-ai-startup/

[^5_3]: https://scholar.google.com/citations?user=P8NRbbYAAAAJ\&hl=en

[^5_4]: https://proceedings.mlr.press/v75/hand18a.html

[^5_5]: https://patents.google.com/patent/US12579725B1/en

[^5_6]: https://patents.google.com/patent/US12205197B1/en

[^5_7]: https://iclr.cc/virtual_2020/poster_B1x1ma4tDr.html

[^5_8]: https://magenta.withgoogle.com/ddsp

[^5_9]: https://arxiv.org/abs/1203.5397

[^5_10]: https://www.therobotreport.com/deep-teaching-helm-ai-applies-level-2-4-autonomous-vehicles/

[^5_11]: https://saemobilus.sae.org/media/sae-tomorrow-today-unsupervised-learning-makes-scalable-autonomy-a-reality-13459

[^5_12]: https://helm.ai/post/helm-ai-signs-70-million-in-commercial-contracts

[^5_13]: https://www.linkedin.com/posts/vladislav-voroninski-83200213_artificialintelligence-neurips-neurips2020-activity-6716381656061743104-N9s4

[^5_14]: https://scholar.google.fr/citations?user=P8NRbbYAAAAJ\&hl=th

[^5_15]: https://helm.ai/post/helmai-driver

[^5_16]: https://www.therobotreport.com/helm-ai-reaches-70m-signed-commercial-contracts-foundation-models/

[^5_17]: https://www.autofutures.tv/topics/the-path-to-a-driverless-future---how-helm.ai-is-building-the-world-s-safest--most-scalable-autonomo/s/3c9d91f3-7241-4b7a-bef4-b16bf92ef275

[^5_18]: https://www.selfdrivingcars360.com/helm-ai-applies-deep-teaching-to-level-2-to-4-autonomous-vehicles/

[^5_19]: https://patents.google.com/patent/US20240371082A1/en

[^5_20]: https://patents.google.com/patent/EP0844626A1/en

[^5_21]: https://patents.google.com/patent/US7502234B2/en

[^5_22]: https://patents.google.com/patent/US20130207767A1/en

[^5_23]: https://patents.google.com/patent/US10740433B2/en

[^5_24]: https://patents.google.com/patent/US5399578A/en

[^5_25]: https://patents.google.com/patent/US8828407B2/en

[^5_26]: https://patents.google.com/patent/US5727565A/en

[^5_27]: https://patents.google.com/patent/US20250272801A1/en

[^5_28]: https://patents.google.com/patent/US20260051091A1/en

[^5_29]: https://patents.google.com/patent/US20250310358A1/

[^5_30]: https://patents.google.com/patent/US8825471B2/en

[^5_31]: https://patents.google.com/patent/CN116611331A/en

[^5_32]: https://patents.google.com/patent/US12210818B2/en

[^5_33]: https://www.linkedin.com/in/aditya-mahajan1

[^5_34]: https://patents.justia.com/examiner/javid-a-amini

[^5_35]: https://techcrunch.com/2020/03/25/helm-ai-raises-13m-on-its-unsupervised-learning-approach-to-driverless-car-ai/

[^5_36]: https://www.eomag.io/article/helm-vlad-voroninski

[^5_37]: https://helm.ai/post/series-a

[^5_38]: https://hao.cnyes.com/post/175820

[^5_39]: https://www.reddit.com/r/IAmA/comments/hg9u8s/im_vlad_voroninski_ceo_of_helmai_we_recently/

[^5_40]: https://stackoverflow.blog/2024/10/11/is-this-the-real-life-training-autonomous-cars-with-simulations/

[^5_41]: https://patents.google.com/patent/US20260179129A1/en

[^5_42]: https://patents.google.com/patent/US11257272B2/en

[^5_43]: https://patents.google.com/patent/US12488578B1/en

[^5_44]: https://patents.justia.com/assignee/helm-ai-inc

[^5_45]: https://helm.ai/post/deep-teaching

[^5_46]: https://helm.ai/post/a-deeper-dive-into-deep-teaching

[^5_47]: https://www.forbes.com/sites/sabbirrangwala/2024/10/31/unsupervised-learning-enables-scalability-for-autonomous-vehicles/


---

# right so one lead i have for audio models is digging into mechanistic models of speech production as one form of "mathematical models for structural and relational assumptions", likening them to capturing the "physics" of speech in the sense voroninski has alluded to physics in helm's models

Yes—mechanistic speech-production models are a concrete candidate for the kind of structural assumptions you mean. They do more than identify correlations in recordings: they specify a constrained process by which hidden physical configurations produce observable sound. That gives you a forward model to interrogate, invert, and potentially train through, without requiring transcripts or another network’s labels. The established name for this approach is **analysis by synthesis**, and acoustic-to-articulatory inversion is the corresponding inverse problem.[^6_1]

There is also a particularly close recent paper: *Reconstructing the Vocal Tract with Differentiable Acoustic Simulation* (**September 2026**). It combines a physical vocal-tract simulator, neural parameterizations, self-supervised acoustic reconstruction, and—separately—a learned generative prior over MRI images. That is unusually close to the combination of physics, optimization, and deep priors you are investigating. It is a research preprint, not proof of the full conversational-model hypothesis.[^6_2]

## 1. What the “physics” would actually constrain

A useful starting hierarchy is:


| Level | What it specifies |
| :-- | :-- |
| Source–filter model | Excitation is shaped by a time-varying acoustic filter |
| Acoustic vocal-tract model | Tract geometry determines wave propagation, reflection, and resonance |
| Articulatory model | Tongue, jaw, lips, and velum determine tract geometry |
| Biomechanical/control model | Anatomical constraints and dynamics govern how those articulators move |

These levels should not be conflated. A model can be acoustically grounded without simulating muscles, and a neural model can expose articulatory coordinates without explicitly solving acoustic physics. The literature contains both approaches.[^6_3][^6_1]

For example, a common approximation describes the tract by its cross-sectional area along its length:

$$
A(s,t),
$$

where $s$ is position from glottis to lips. A physical simulator maps this geometry and an excitation signal into output sound:

$$
x_{\mathrm{mouth}}
=
\Phi\!\left(A(s,t),u_{\mathrm{glottis}}(t),\xi\right).
$$

Here $\xi$ can represent additional sources or effects such as turbulence. The 2026 simulator uses an acoustic-tube model, glottal excitation, and a differentiable turbulence approximation to model vowels and consonantal sounds.[^6_2]

This imposes relationships that arbitrary spectrogram reconstruction does not:

- Changing geometry changes the tract’s resonances.
- A constriction affects both propagation and potential noise generation.
- Different frequency components are coupled through a shared physical configuration.
- Neighboring moments can be coupled through an articulatory trajectory rather than independently fitted spectra.[^6_1][^6_2]

That is the substantive “physics” connection: many observations must be explainable by the same underlying mechanism.

## 2. Where the teaching signal comes from

The model does not need to be told, “this recording contains this tongue configuration.”

Instead, it proposes a configuration, synthesizes its acoustic consequences, and measures the discrepancy:

$$
x
\xrightarrow{E_\phi}
\widehat A,\widehat u
\xrightarrow{\Phi}
\widehat x,
$$

$$
\mathcal L(\phi)
=
\sum_r
D_r\!\left(
\mathcal T_r x,\,
\mathcal T_r\widehat x
\right)
+
\lambda R(\widehat A,\widehat u).
$$

This is an illustrative objective:

- $\mathcal T_r$ could be your multiresolution STFT or wavelet analyses.
- $R$ could constrain geometry, trajectories, or latent plausibility.
- The physical simulator supplies the relationship between proposed causes and measured consequences.

The 2026 work implements this basic pattern: an encoder predicts tract area functions, a differentiable simulator reconstructs speech, and the encoder is trained without paired speech–tract geometry targets. Its glottal input is estimated separately with a pitch tracker, so not every causal variable is jointly inferred.[^6_2]

No separate teacher’s answers need to be imitated. The learning signal arises from the relationship between the inferred configuration and its consequences under the forward model.

## 3. The strongest connection to deep generative priors

A physically possible tube shape is not necessarily an anatomically plausible human vocal tract. That creates a natural place for a learned prior.

For example:

$$
z
\xrightarrow{G_\theta}
\text{candidate anatomy}
\xrightarrow{\Psi}
A(s,t)
\xrightarrow{\Phi}
\widehat x.
$$

Now inference searches over latent variables $z$, rather than arbitrary tract shapes:

$$
\widehat z
=
\arg\min_z
D\!\left(
x,\,
\Phi(\Psi(G_\theta(z)),u)
\right).
$$

This is not merely hypothetical. In the MRI experiment of the 2026 paper, the authors:

1. Train a StyleGAN2 generator on vocal-tract MRI images.
2. Extract tract area functions differentiably from generated images.
3. Feed those areas into their acoustic simulator.
4. Optimize a sequence of generator latents to match a target recording.[^6_2]

The acoustic simulator connects the generated anatomy to sound; the image generator restricts anatomy to a learned distribution.

The important provenance distinction is that this uses MRI data to learn the anatomical prior, but does not require paired speech–MRI examples for that inversion procedure. “Unpaired” is not the same as “audio-only.”[^6_2]

Conceptually, this is a close match to your lead: a learned prior supplies plausible hidden structure, and a mechanistic observation model makes that structure accountable to measurements.

## 4. Your splines and wavelets now have clearer roles

They need not themselves constitute the entire model.

### Splines can parameterize the hidden process

An illustrative positive area function could be

$$
A(s,t)
=
\operatorname{softplus}
\left(
\sum_{i,j}\beta_{ij}B_i(s)C_j(t)
\right).
$$

That gives you a controlled function class for geometry across space and time. You could compare it with a neural field, a learned anatomical generator, or a hybrid parameterization.

This comparison matters beyond compression. The 2026 paper reports that changing the parameterization of tract geometry—from independently optimized discrete areas to a neural field—substantially improved optimization in its experiments. It also reports smoother optimization behavior from its frequency-domain simulation formulation than from its time-domain implementation. These are empirical findings about that system, not general guarantees of a benign landscape.[^6_2]

So your choice of basis could influence both what configurations are expressible and how easily optimization reaches them.

### Wavelets can define what evidence the model must explain

You can retain waveform access while using several analysis views to compare observed and synthesized audio:

$$
D(x,\widehat x)
=
\sum_r
\alpha_r
D_r\!\left(\mathcal T_r x,\mathcal T_r\widehat x\right).
$$

Your hypothesis would be that carefully selected multiresolution measurements provide a more informative or better-conditioned discrepancy than one fixed-resolution representation.

The key distinction is:

> The transform organizes the measurements; the production model couples them through shared causes.

That is a stronger formulation than hoping that sufficiently rich $(t,f)$ tokens alone discover the relevant mechanism.

## 5. The hard issue is not only synthesis—it is identifiability

A production model can constrain learning without uniquely recovering the actual anatomy.

The 2023 paper *Vocal Tract Area Estimation by Gradient Descent* demonstrates this directly: visibly different area functions can have very similar frequency responses. Its method matches vowel sounds using inverse filtering and gradient-based optimization of a vocal-tract model, but additional degrees of freedom make recovery of the original geometry less precise even when the spectrum is matched closely.[^6_1]

There are therefore at least three different success criteria:

1. Acoustic adequacy: does the inferred configuration reproduce the sound?
2. Physical plausibility: could a realistic vocal system produce it?
3. Anatomical accuracy: is it close to what this speaker actually did?

You might obtain the first two without the third—and still learn useful representations.

A related 2024 study, *Decode, Move and Speak!*, found that an agent could produce largely intelligible imitations while its inferred articulatory trajectories remained inconsistent with human trajectories. Its synthesizer was itself learned from paired articulatory–acoustic data, so it is not a purely physics-derived, audio-only solution. But its findings are directly relevant to the distinction between sounding right and recovering the right mechanism.[^6_3]

This is where information geometry becomes operational: you would want to identify which changes in the latent configuration produce distinguishable acoustic changes, and which directions remain weakly constrained. A useful model may need uncertainty over configurations rather than a single asserted reconstruction.

## 6. What this could contribute to a native-audio foundation model

I would formulate the potential benefit as a hypothesis about representation learning:

> Predicting speech through a constrained production process may encourage the model to organize acoustic variation around reusable causes rather than memorize undifferentiated waveform patterns.

Possible consequences to test include:

- More compact descriptions of speech dynamics.
- Better separation of recording effects from production variables.
- Features that transfer across speakers.
- A more structured space for clustering or tokenization.
- Better predictive learning at a fixed data or compute budget.

These are not established consequences of inserting an articulatory bottleneck. There is some encouraging evidence for complementary acoustic and articulatory representations: the 2024 study found that combining them improved phonetic discrimination, with the two modalities emphasizing different distinctions. But it also found that recovering that complementarity through inferred articulation remained difficult.[^6_3]

I would therefore not assume the conversational model must consume only articulatory variables. A hybrid representation could preserve acoustic evidence alongside inferred production structure.

## 7. The most useful papers for this particular lead

| Work | Why it matters | Main limitation to keep in view |
| :-- | :-- | :-- |
| *Vocal Tract Area Estimation by Gradient Descent* (2023) | Clear white-box inversion of a source–filter/waveguide model; exposes geometric ambiguity | Focuses on vowels and a restricted synthesizer |
| *Decode, Move and Speak!* (2024) | Connects articulatory inference, unit discovery, and self-supervised learning | Uses a pretrained articulatory synthesizer derived from paired measurements; inferred gestures remain imperfect |
| *Articulatory Synthesis of Speech and Diverse Vocal Sounds via Optimization* | Extends optimization-based matching through a vocal-tract synthesizer | Sound matching is not equivalent to learning a general conversational representation |
| *Reconstructing the Vocal Tract with Differentiable Acoustic Simulation* (2026) | Most direct combination of physical simulation, optimization, neural parameterization, and a deep generative prior | Preprint; does not establish unique anatomical recovery or conversational-learning gains |

[^6_4][^6_1][^6_3][^6_2]

## Bottom line

This is a more concrete lead than a generic appeal to physics-informed learning. Speech production gives you a candidate causal forward model, measurable reconstruction constraints, structured latent variables, and a natural place for learned anatomical or dynamical priors. Recent work demonstrates that these can support learning without paired articulatory labels—and one recent paper combines nearly the exact ingredients you are describing.[^6_2]

The open question for your project is not whether such a model can “teach” anything. It demonstrably can constrain acoustic inference. The consequential question is which production-level constraints yield representations that improve subsequent audio prediction and conversational learning, without forcing the model to discard information the production model does not capture.

<span style="display:none">[^6_10][^6_11][^6_12][^6_13][^6_14][^6_15][^6_5][^6_6][^6_7][^6_8][^6_9]</span>

<div align="center">⁂</div>

[^6_1]: https://arxiv.org/html/2307.04702

[^6_2]: https://arxiv.org/html/2609.36737v1

[^6_3]: https://direct.mit.edu/coli/article/50/4/1345/123788/Decode-Move-and-Speak-Self-supervised-Learning-of

[^6_4]: https://openreview.net/pdf?id=kIDxwvWznF

[^6_5]: https://labs.smule.com/blog/inside-voice/

[^6_6]: https://people.eecs.berkeley.edu/~gopala/

[^6_7]: https://www.alphaxiv.org/@cheol-jun-cho

[^6_8]: https://aclanthology.org/2025.emnlp-main.1217.pdf

[^6_9]: https://www.isca-archive.org/interspeech_2024/bandekar24_interspeech.pdf

[^6_10]: https://www.qscience.com/downloadpdf/view/journals/qfarf/2012/1/article-AESNP6.pdf

[^6_11]: https://www.semanticscholar.org/paper/Unsupervised-Acoustic-to-Articulatory-Inversion-Sun-Huang/e0d843bf85d500db0ed6a76cb2872780cddb7c0d

[^6_12]: https://files.eric.ed.gov/fulltext/EJ1211908.pdf

[^6_13]: https://ui.adsabs.harvard.edu/abs/2001PhDT........84H/abstract

[^6_14]: https://helm.ai/post/a-deeper-dive-into-deep-teaching

[^6_15]: https://www.reddit.com/r/IAmA/comments/hg9u8s/im_vlad_voroninski_ceo_of_helmai_we_recently/


---

# well this is where i'm not sure which levels of detail are relevant. it might suffice to have a solid source-filter model that can be learned/fitted from data plus maybe acoustic vocal-tract for some more detail. i dont think i need my acoustic teacher to be modeling biomechanics per se, i need it to generate highly realistic signals however

Yes—a learned source–filter model is a reasonable level to start at. You do not need biomechanical fidelity merely to obtain highly realistic speech. Neural source–filter systems demonstrate that a comparatively simple production bias—structured excitation followed by learned filtering—can support high-quality waveform generation. What those results establish is synthesis capability, not yet that the same model supplies useful unsupervised teaching constraints.[^7_1][^7_2]

I would separate two requirements:

1. Generative adequacy: can the model represent the signals your training recordings contain?
2. Structural usefulness: does its parameterization make inference and learning easier or more meaningful?

For your purpose, neither anatomical detail nor perceptual realism alone guarantees both.

## The relevant spectrum is not “simple versus realistic”

There are several ways to distribute complexity:


| Design | Explicit structure | What the learned components handle |
| :-- | :-- | :-- |
| Classical source–filter | Excitation plus a time-varying filter | Parameter trajectories |
| Differentiable DSP | Harmonic/noise sources, glottal pulses, resonant or LPC filters | Parameter estimation and possibly source shape |
| Neural source–filter | Structured excitation and a source/filter architectural separation | Flexible waveform transformations |
| Acoustic tract model | Wave propagation through tract geometry | Geometry, excitation, and possibly correction terms |

These are alternative inductive biases, not a monotonic ladder in perceptual quality. The differentiable-DSP literature includes both explicitly parameterized filters and highly flexible neural filters.[^7_3]

For example:

- The original neural source–filter work uses sine-based excitation, dilated-convolution filtering, and acoustic conditioning. Its best model matched or exceeded the authors’ WaveNet baseline in their experiments.[^7_1]
- Source-Filter HiFi-GAN incorporates source–filter structure into a neural waveform generator and reports improvements over its baselines on singing-voice generation. That result should not be generalized to all conversational speech conditions.[^7_2]
- HiFi-Glot uses neural glottal excitation with differentiable resonant filters, targeting high-quality speech alongside explicit formant control.[^7_4]

So “not modeling biomechanics” does not force you into an old-fashioned, obviously synthetic vocoder.

## Where I would put the initial detail

For your research goal, I would initially spend model capacity on the excitation, time variation, and stochastic components—not detailed anatomy.

### 1. A sufficiently expressive excitation model

A perfectly periodic impulse train plus a single white-noise component is a useful starting abstraction, but potentially a restrictive final model.

The DDSP review specifically notes that sinusoidal excitation can produce artifacts in less periodic expressive phonation, including creaky and breathy voices. It discusses richer alternatives such as cyclic-noise excitation and learned mixtures of harmonic and noise components.[^7_3]

An illustrative source could be

$$
e(t)
=
e_{\mathrm{quasiperiodic}}(t;\,F_0,\alpha)
+
e_{\mathrm{aperiodic}}(t;\,\beta),
$$

where $\alpha$ and $\beta$ control more than amplitude: pulse shape, spectral characteristics, irregularity, and stochastic structure.

That is a proposed parameterization, not a claim that these two terms uniquely correspond to physical causes.

### 2. Time-varying filtering with adequate flexibility

You could begin with stable LPC, pole–zero, or resonant-filter structures and compare them with a neural filter. GOLF, for example, combines glottal-flow-inspired wavetables with differentiable LPC filters for harmonic and noise components. Its published setting is singing, but the architecture directly illustrates this middle level of physical detail.[^7_5]

The important question is not initially whether a filter coefficient maps to a particular tongue position. It is whether the filtering family can explain the spectral transformations present in the data while remaining tractable to fit.

### 3. A mechanism for departures from the core model

My proposed starting architecture would be:

```text
structured excitation
          ↓
time-varying structured filter
          ↓
bounded learned correction
          ↓
separate recording/channel model
```

“Bounded” matters. If an unrestricted correction network can generate the entire waveform, the source–filter path may become decorative. Conversely, if it is too restricted, the model may distort its nominally interpretable variables to explain effects outside its capabilities.

That balance is something to measure through ablations and interventions—not something an architectural diagram resolves.

## Realism is necessary, but the inverse problem is the deciding test

For a conventional vocoder, sounding realistic when given good conditioning is a major success.

For your teaching mechanism, you also need to fit or infer the relevant variables from unlabeled recordings. Those are different accomplishments. NSF systems are typically demonstrated as waveform generators conditioned on acoustic features; their synthesis results do not establish that an unsupervised encoder will discover the desired decomposition.[^7_1]

There is a basic ambiguity even in a simplified source–filter model:

$$
X(\omega)=E(\omega)H(\omega).
$$

For an admissible nonzero factor $C(\omega)$,

$$
E'(\omega)=E(\omega)C(\omega),
\qquad
H'(\omega)=\frac{H(\omega)}{C(\omega)}
$$

gives the same output.

Thus, realistic reconstruction does not uniquely identify source and filter. You need conventions, priors, restricted function classes, or additional relational constraints.

For your project, the useful questions become:

- Do fitted variables remain stable across different recording conditions?
- Does changing an excitation variable have a consistent effect?
- Can the model explain new speakers without arbitrary reorganization of its latent space?
- Are hard-to-fit segments associated with genuine model mismatch, or merely failed optimization?
- Does the inferred structure improve subsequent prediction compared with an equally capable unstructured representation?

You do not necessarily need anatomically “true” variables. You do need a decomposition that is sufficiently consistent and useful.

## When would acoustic vocal-tract detail earn its place?

I would add it when it solves a demonstrated problem, rather than because it is a more complete physical description.

For example, a tract model might be worth introducing if it:

- Couples resonances in a useful way that the existing filter does not.
- Makes cross-speaker variation easier to represent.
- Improves inversion or extrapolation.
- Reduces the capacity needed to obtain equivalent signal quality.

Those are hypotheses to test.

One especially useful intermediate design is explicit resonant filtering with learned excitation. HiFi-Glot is relevant because it pursues controllable formant structure without requiring a full biomechanical simulation. It therefore sits close to the level of abstraction you are describing.[^7_4]

The warning is that greater explicit physical detail does not automatically make inference simpler. Even compact differentiable-DSP models encounter difficult optimization over oscillator frequencies and stability issues with recursive filters.[^7_3]

## What “highly realistic” should mean in your evaluation

I would test three distinct levels rather than use one listening score.


| Test | What it isolates |
| :-- | :-- |
| Direct per-recording parameter optimization | Whether the generator can represent the signal at all |
| Encoder-based reconstruction | Whether the variables can be inferred efficiently from audio |
| Sampling or continuation from a learned prior | Whether the model generates plausible trajectories without being handed the answer |

A model can pass reconstruction and fail generation because the fitted trajectories occupy a complicated, poorly modeled distribution. It can also generate convincing generic speech while failing to explain a particular recording faithfully.

For your intended conversational domain, I would deliberately include difficult phonation, rapid transitions, non-speech vocalizations, and overlapping-source recordings—not just clean, steady voiced speech. The documented weaknesses of simple excitation models make expressive phonation a particularly informative stress test.[^7_3]

## My revised recommendation

Start with a **hybrid source–filter generator**: expressive excitation, structured time-varying filtering, carefully limited learned flexibility, and an explicit distinction between generated speech and recording effects. Treat additional tract acoustics as an experimentally justified extension, not a prerequisite.

That is consistent with the evidence that source–filter inductive biases can coexist with high-quality synthesis. More importantly, it matches your objective: find the least elaborate generative structure that both covers the signal distribution and creates useful constraints for learning—not the most biologically detailed simulator.[^7_4][^7_1]

<span style="display:none">[^7_10][^7_11][^7_12][^7_13][^7_14][^7_15][^7_16][^7_17][^7_18][^7_19][^7_20][^7_21][^7_22][^7_23][^7_24][^7_25][^7_26][^7_27][^7_28][^7_29][^7_30][^7_6][^7_7][^7_8][^7_9]</span>

<div align="center">⁂</div>

[^7_1]: https://arxiv.org/abs/1904.12088

[^7_2]: https://arxiv.org/abs/2210.15533

[^7_3]: https://www.frontiersin.org/journals/signal-processing/articles/10.3389/frsip.2023.1284100/full

[^7_4]: https://arxiv.org/abs/2409.14823v2

[^7_5]: https://arxiv.org/html/2306.17252v3

[^7_6]: https://arxiv.org/html/2508.14709v1

[^7_7]: https://comma.eecs.qmul.ac.uk/assets/pdf/Hayes_DDSP_Review.pdf

[^7_8]: https://www.emergentmind.com/topics/differentiable-dsp-vocoders

[^7_9]: https://www.semanticscholar.org/paper/Neural-Source-filter-based-Waveform-Model-for-Wang-Takaki/dc16094d371efc11039952237750331cb622ba4d

[^7_10]: https://ieeexplore.ieee.org/document/10095298

[^7_11]: https://nii-yamagishilab.github.io/samples-nsf/

[^7_12]: https://ui.adsabs.harvard.edu/abs/2018arXiv181011946W/abstract

[^7_13]: https://papers.cool/venue/INTERSPEECH.2018?group=Speech Synthesis

[^7_14]: https://github.com/MaxMax2016/nsf-hifigan

[^7_15]: https://github.com/chomeyama/SiFiGAN

[^7_16]: https://archives.ismir.net/ismir2022/paper/000008.pdf

[^7_17]: https://www.alphaxiv.org/@lauri-juvela

[^7_18]: https://ar5iv.labs.arxiv.org/html/2409.14823

[^7_19]: https://arxiv.org/html/2609.29923v1

[^7_20]: https://perezpoz.github.io/SFNeuralFormants

[^7_21]: https://github.com/iamycy/golf

[^7_22]: http://ismir2023program.ismir.net/static/posters/220.pdf

[^7_23]: https://www.semanticscholar.org/paper/GOLF:-A-Singing-Voice-Synthesiser-with-Glottal-Flow-Yu-Fazekas/ee6a6fb0bdcafcd4784d8bd5bdf1cf00793a693c

[^7_24]: https://dblp.org/rec/journals/corr/abs-2409-14823

[^7_25]: https://arxiv.org/list/eess.AS/2024-09?skip=475\&show=25

[^7_26]: https://arxiv.org/search/cs?searchtype=author\&query=Henter,+G+E

[^7_27]: https://arxiv.org/list/cs/2024-09?skip=6075\&show=2000

[^7_28]: https://arxiv.org/list/cs.SD/2024-09?skip=15\&show=2000

[^7_29]: https://arxiv.org/list/eess/2024-09?skip=825\&show=2000

[^7_30]: https://github.com/PupuAI/HiFi-Glot

