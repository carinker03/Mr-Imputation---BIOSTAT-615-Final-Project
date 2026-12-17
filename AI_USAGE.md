# AI-assisted development

This project was developed with AI assistance alongside the author's scientific judgment and review. AI tools contributed substantially to implementation, optimization, visualization, testing, and integration; the author retained responsibility for the scientific motivation, biological assumptions, mathematical understanding, interpretation, quality control, and repository management.

## Tools used

- **GitHub Copilot in VS Code**, with Copilot Fusion (GPT-6-Luna), was the primary coding agent.
- **ChatGPT** supported specification development, conceptual discussions, grilling sessions, and troubleshooting.
- **Google AI Overview, ChatGPT, and Copilot** supported deployment troubleshooting.

## Workflow and oversight

I began with an extensive grilling session of approximately 30 questions to develop a detailed project specification. The coding agent received the complete specification, but implementation proceeded incrementally. I used additional grilling sessions when requirements were ambiguous or new features were introduced.

I inspected intermediate outputs and gave feedback before broadening the project's scope. The agent handled much of the implementation, optimization, visualization, testing, and integration. I remained responsible for reviewing the scientific assumptions and results rather than treating generated code or explanations as scientific validation. Research and discussions with my advisor informed subsequent development decisions.

## Development examples

### Successful delegation: HMM visualization

The agent helped implement interactive Viterbi paths and posterior probability heatmaps. This transformed the probability tables encountered in class into visual representations that could be explored locus by locus. I evaluated the mathematical meaning of the displays, inspected their behavior, and refined their explanations. The resulting app also presents forward and backward state views so users can compare the calculations that contribute to posterior state probabilities.

### Course correction: genetic distance

My initial understanding of the model overlooked that SNPs can be separated by varying genetic distances. The coding agent implemented the assumptions it was given without questioning that scientific simplification, showing that faithful implementation is not a substitute for checking whether the assumptions are complete. Further research led me to refine my understanding of this issue. In the current implementation, the backend can accept explicit genetic positions and a reset rate to calculate distance-dependent copying-state reset probabilities; the interactive simulator does not generate realistic genetic positions.

## Responsible interpretation

The application is an educational synthetic simulator, not a production imputation tool. AI-assisted implementation and successful software tests do not establish that its synthetic populations or biological assumptions are realistic. I reviewed the mathematical meaning and presentation of the model and interpret its results within those limitations. Synthetic experiments may help generate questions for later literature review or real-data work, but do not by themselves establish biological findings.
