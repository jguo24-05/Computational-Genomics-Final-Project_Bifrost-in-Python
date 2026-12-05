Computational Genomics Final Project:

Goals by next week:
1. Finish reading Bifrost Paper (Everyone)
2. Come up with class for De Bruijn Graph (Everyone)
3. Start making naive brute force implmentation De Bruijn Graph 
4. Make test cases?

Do 1: Reconvene on Friday 11 am;

Dataset used:
Samonella enteriditis refseq genome: https://www.ncbi.nlm.nih.gov/datasets/genome/GCF_977070865.1/
Samonella typhimurium refseq genome: https://www.ncbi.nlm.nih.gov/datasets/genome/GCF_000006945.2/

## 1.3 Presentations

Your group will present your project twice, once in the week of Monday, 11/9/2026, and once at the end of the semester. The 601.447 final presentations take place during or shortly after our final exam slot (12/15/2026, 9am to 12pm). The 601.647 final recordings are due by 11:59PM on 12/15/2026. We will post a sign-up sheet for presentation slots on Courselore about two weeks before each presentation period.

**601.447** For both presentations, your group will sign up for a 30 minute presentation slot. The 30-minute slot will start with your team giving the 10-minute presentation, with each group member presenting for about an equal part of the time. Two members of the teaching team (or, possibly, members of the professor's research group) will be present. The presentation should use visual aids to reinforce your arguments. Prepare an outline of what you want to say and rehearse it beforehand to ensure you do not go far over the allotted presentation time. A common mistake is to try to cover too much material in a short time. After the presentation, the teaching team members will ask questions about your work and your individual contributions.

**601.647** For both the mid- and final project presentations, your group will submit a 10-minute recording of your presentation, including at least slides and audio. The mid-project recording is due by 11/13/2026, 11:59PM, and the final recording is due by 11:59PM on 12/15/2026. Submit each recording by emailing a link to it to cs447@cs.jhu.edu, and make sure the link is viewable by the teaching team. Including video of the speaker is preferred but optional. Please indicate on the slides/screen who is speaking at all times. We suggest recording it using something like QuickTime, Camtasia or Zoom and storing/sharing it using OneDrive. It is fine if your presentation is a collection of videos, e.g. if different team members recorded their portions separately. If so, be sure to indicate what order we should watch them in, e.g. in the file names. Since a recording has no live question period, we assess each member's individual contribution from their portion of the recording and from the description of who did what in your write-up (see Section 1.7); we may also contact you with follow-up questions.

> **Note:** If you prefer, you may also request to give your presentation live and in-person, like the 447 teams are doing. If you wish to present live, email cs447@cs.jhu.edu to arrange this.

**Both 601.447 & 601.647** Use your presentation to cover the main points and the points that are most amenable to visual/oral presentation. For example, if you implemented a complicated algorithm, showing an example of how it works might be a better use of your presentation time than a detailed walk through the algorithm code.

### Group grading criteria

- Was the project clearly motivated?
- Were the goals explained clearly?
- Was the proposed work put in proper context relative to prior work?
- Was speaking time distributed evenly amongst group members?
- Was the discussion organized in a way that promoted understanding of the underlying topic?
- Was the discussion organized in a way that promoted understanding of the proposed approach?

### Individual grading criteria

- Did the speaker use a clear, audible voice?
- Was time used appropriately (not too short or too long)?
- Were visual aids used appropriately?

While we have high expectations of the presentation, we are not trying to mimic a real-world professional setting with proper attire, etc.

---

## 1.4 Deliverables

Your group will submit all of your final deliverables by **11:59pm 12/11/2026**. Submit to the "Final Project Deliverables" section on Gradescope. Include:

- **Source code** for all software produced and a detailed README that helps us navigate your code. We should be able to easily reproduce the results you describe in your report. Tell us how to do this in your README.
- **A write-up** of no more than 7 pages, submitted as a PDF using an 11-point font and 1-inch margins. The bibliography and the "Author contributions" section do not count toward the 7 pages. Please follow the format description in Section 1.7 below.
- **A detailed (at least 1 paragraph) description of who in the group did what.** Include it in your write-up as the "Author contributions" section described in Section 1.7.

---

## 1.5 Late policy

The late policy for the final project is separate from the late policy for homework. You cannot use homework late days for the final project. You may continue to submit materials up to 48 hours after the deadline, but you will be penalized. We will determine the penalty based on how late you are and how much of the submission is late. Materials submitted more than 48 hours past the deadline will not be considered.

---

## 1.6 Source code

Use GitHub (<https://github.com>) or a similar site for collaborating and for storing your code. But you must submit your actual code (not just a link to GitHub) directly to us. We will grade only code that has been submitted directly. If you used code from other people, credit them as described in Section 1.8. We will try to run your software on the undergraduate or graduate Computer Science clusters. These are the same clusters you use for your homework assignments. If your project has exceptional computational needs (e.g. lots of RAM, a GPU or other special-purpose hardware) please let us know ahead of time so we can plan accordingly.

Although some code examples in class are presented as Jupyter/Google Colab notebooks, this is not an appropriate form for your code submission to take. Rather, your code should be executable on the command line in a similar way to your Homework solutions.

---

## 1.7 Write-up

Your write-up should state the names of all authors, the date (just the semester is fine), and the title of the project. It should then have the following sections:

1. **Abstract** (1 paragraph): Briefly describe essence of your project: background, significance, your proposed approach, and your conclusions.
2. **Introduction:** Why work on this? What do you hope to accomplish? Why your approach? What do you conclude overall?
3. **Prior work:** What did you read? What did others accomplish before you?
4. **Methods and software:** What did you implement? Why? How?
5. **Results:** How well did your method work compared to others?
6. **Conclusions:** What did you learn? What should we come away with?
7. **Author contributions** (at least 1 paragraph): Who in the group did what? This section does not count toward the 7-page limit.
8. **Literature cited:** What papers are related to your project?

Unlike a typical research paper, your write-up can and should describe everything you did in the project, not just the successful parts. If you spent time thinking about something, researching something or implementing something, even if it ended up not working well and being discarded, go ahead and describe this in the write-up. If there was a method you considered, or started to implement but abandoned, mention this in "Methods and software" and describe why you chose not to go with it. Keep these descriptions brief so that they fit within the page limit; a few sentences each is usually enough.

In the Results section, present a thoughtful evaluation of your method. Compare to other methods. If comparison is only really possible using synthetic ("simulated") data, that is fine. Ideally, your comparisons should involve both synthetic and real data. The following page has suggestions for where to obtain relevant data: <http://bit.ly/CG_GettingData>. If you need more help finding an appropriate dataset, ask us.

Paper citations should be specific and complete. We do not require any particular citation style.

---

## 1.8 Crediting other humans and AIs

If you used code from other people, be very careful to credit them and provide a link to exactly where you obtained the code in your README. Likewise, if you quote from a paper or website in your write-up, credit the paper or website you are quoting.

Note that the Syllabus has specific information about use of AI assistants for the final project. In brief, we discourage their use for the final project. In our experience, AI assistants cannot do much to help you make your project more substantial or interesting. If you do use AI assistants, you must clearly describe how you used them, similarly to how you did on the homework. We reserve the right to penalize projects that make excessive use of AI.

---

## 1.9 Grading

You will be graded in the following categories. We give rough estimates for point values, but final point values will be decided later.

- Is the submitted code clean, easily navigable and well documented? (15%)
- Can we easily reproduce results in the writeup? (15%)
- Write-up:
  - Abstract and introduction (8%)
  - Prior work and literature cited (8%)
  - Methods and software, results, conclusions (29%)
- Presentations (grading discussed above) (25%)