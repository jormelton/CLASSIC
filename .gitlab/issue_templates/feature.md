# Checklist:

Description of feature:

Relevant references or plots (if any):

## Early stages

* [ ] Brought idea forward to CLASSIC group for discussion. {Group approval not required, but input can be helpful} 
  * Date: 
* [ ] Created new branch for feature in **own CLASSIC/AMBER/generalTools fork** from the present `develop` branch (or applicable main dev branch in the repo).
  * Do not allow your new feature branch to become stale! Regularly pull the `develop` branch until you reach a stage where branch stability is important.
* [ ] Coded up new feature (or created new geophysical inputs, etc.)
  * Ensure new code follows best practices: modular, completely documented using Doxygen syntax, maintainable, and readily adaptable for future changes and enhancements. See model coding convention in the CLASSIC repo under `documentation/codingConventions.md`
* [ ] Ensured the code compiles for `gfort` and `ifort` compilers in `debug=on` and `debug=off` modes.
* [ ] Ran the compiled code from both compilers for any obvious errors. 
* [ ] (If applicable) Generated plots of mathematical relationships and included them in model documentation (e.g. change in Q10 function with temperature). See `src/base/heterotrophicRespirationMod.f90` for an example.
* [ ] (If applicable) Added new/removed obsolete variables from model restart files across all domains
* [ ] (If applicable) Added new restart files to the common area (scrd530)

## Evaluation stage 

Not all features will need to go through all modes of evaluation. Check only those applicable. In general, however, most new features should be tested across all applicable frameworks. Additionally, there are many model switches which could be investigated (e.g. N cycle on/off). Best judgement should be used to determine what model behaviour could be impacted and thereby which model variants/switches need examination to understand the new feature behaviour. This list below is a minimum and should be expanded/edited as needed. The main idea is to ensure a developer tests and thinks about the various applications of the model.

* [ ] (If applicable) Code verified to have no bit pattern changes if: 1) feature is switched off, or 2) feature is designed to have no impact on model computation
  * Test applied: {add details - if test **not performed**, provide justification}
* [ ] (If applicable) Ran new feature through all CBC sites and plotted performance against benchmark (e.g. the develop code branched from)
  * {append plots or presentation or put link to persistent location}
  * Notes about performance: 
* [ ] (If applicable) Ran new feature through Canada simulations and plotted performance against benchmark (e.g. the develop code branched from)
  * {append plots or presentation or put link to persistent location}
  * Notes about performance: 
* [ ] (If applicable) Ran new feature through global offline simulations and plotted performance against benchmark (e.g. the develop code branched from)
  * {append plots or presentation or put link to persistent location}
  * Notes about performance: 
* [ ] (If applicable) Ran new feature through CanESM/AM simulations and plotted performance against benchmark (e.g. the develop code branched from)
  * {append plots or presentation or put link to persistent location}
  * Notes about performance: 

## Discussion stage

* [ ] Evaluation stage material presented for group discussion
  * Date: 
  * Link to file: (if not just the links above):
  * Relevant notes from discussion:
* How should this new feature be used? `Option` means that the feature/change is retained in the code/frameworks but is not selected as the model default. `Default` defines if the feature/change has been chosen to be the preferred parameterization/framework to be used in model runs. The choice of `default` or `option` should be made during the group discussions of this new feature. 
  * [ ] Site-level (option)
  * [ ] Site-level (default)
  * [ ] Canada offline (option)
  * [ ] Canada offline (default)
  * [ ] Global offline (option)
  * [ ] Global offline (default)
  * [ ] Coupled model (option)
  * [ ] Coupled model (default)
* [ ] Code documentation updated to reflect applicable uses

## Merge request

**All code brought into `develop` needs to be done via a [merge request](https://gitlab.science.gc.ca/CanESM/technical_development_cycle/-/wikis/code-review-policies) whereby the code is reviewed by a colleague before merged**. Follow merge request best practices as much as possible. It is possible that merge requests should be happening throughout the course of the feature development (e.g. if the new feature is protected by switch and has no impact upon model otherwise - smaller code merges are preferred).

* [ ] Reviewed own code before assigning the merge request
* [ ] Kept scope small and focused as much as possible
* [ ] Ensured consistency with coding standards
* [ ] Avoided unnecessary or irrelevant files being added
* [ ] (If applicable) Ran Doxygen to generate the documentation and inspected 
* [ ] Created a new merge request in the CLASSIC repo merging to `develop`. 
    * Ensure the merge request is linked to this issue so the reviewer can readily see the evaluation stage materials alongside the code.
  * Merge request #: 

## Wrap up 

* [ ] All code is fully merged into `develop` via [squash and merge](https://docs.gitlab.com/ee/user/project/merge_requests/squash_and_merge.html) strategy
* [ ] CLASSIC group has been notified of the closure of this issue
  * [ ] CLASSIC developers reminded to sync the `develop` branch in their forks
* [ ] (If applicable) Citation of paper describing new feature: